#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Independent ChemSpider -> element-set collection for ONE target element.

Reproducibility example for a 103-element composition-space research dataset:
H through Lr; element sets of size 2-10; stoichiometric coefficients discarded.
All element-filter branches for target X are processed without excluding any
other in-universe element at the ROOT query. Oversized queries are split, and
fully specified over-cap branches are verified by molecular-formula probes.

Checkpoints make interrupted runs resumable; final TXT appears ONLY after all
required branches have been completed. Requires: pip install requests.
Do not publish API credentials. Observe ChemSpider API terms and rate limits.
"""
from __future__ import annotations

import argparse
from collections import Counter, deque
import hashlib
import json
from itertools import combinations
import datetime as datetime
import email.utils
import html
import os
from pathlib import Path
import re
import sys
import tempfile
import time
from typing import Any, Callable

import requests

BASE = "https://api.rsc.org/compounds/v1"
ELEMENTS = tuple("""H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og""".split())
ELEMENT_SET = set(ELEMENTS)
# Split frequent elements first so overlarge search results can be partitioned.
PREFERRED = tuple("O C H N S F Cl P Na K Si Br I B Fe Cu Mg Ca Al Co Ni Zn Mn Cr Se Li Ti V Zr La Sr Ba As Ge Ag Au Pt Pd Sn Pb Rb Cs Y".split())
SPLIT_ORDER = tuple(dict.fromkeys(PREFERRED + ELEMENTS))
TOKEN = re.compile(r"[A-Z][a-z]?|\d+(?:\.\d+)?|[(){}\[\]+\-^·.]|\s+")
SUB_SUP = str.maketrans("₀₁₂₃₄₅₆₇₈₉⁰¹²³⁴⁵⁶⁷⁸⁹", "01234567890123456789")
MAX_INCLUDE = 15
MAX_EXCLUDE = 100
TRANSIENT_HTTP = {500, 502, 503, 504}
# Explicit quota errors, not ordinary burst-rate 429 messages.
QUOTA_TEXT = re.compile(
    r"quota.{0,40}(?:exceed|exhaust|reach|limit)|"
    r"(?:daily|monthly|total|subscription|account|api|request|query)\s+"
    r"(?:usage\s+)?(?:quota|allowance)\s*(?:exceed|exhaust|reach|limit)?|"
    r"(?:daily|monthly)\s+(?:request|query|api)\s+limit\s+(?:exceed|reach)|"
    r"(?:usage|credits?)\s+(?:exhaust|limit\s+reach)|"
    r"(?:requests|queries)\s+(?:per\s+day|per\s+month)\s+(?:exceed|reach)", re.I)


class ExtractionError(RuntimeError):
    pass


class QueryNeedsRestart(ExtractionError):
    """Some ChemSpider query IDs may not be usable with a different API key."""


class APIHTTPError(ExtractionError):
    def __init__(self, code: int, path: str):
        super().__init__(f"HTTP {code} on {path}")
        self.status_code = code


# ChemSpider search IDs may be scoped to the key that created them.
# Do not reuse an existing query ID after switching credentials.
QUERY_SCOPED_PATH = re.compile(r"^/filter/[^/]+/(?:status|results)$")
PERMANENT_QUOTA = re.compile(
    r"quota|allowance|credits?|(?:daily|monthly|weekly|total|subscription|account|"
    r"api[ _-]?key|call|request|query)[\s\w_-]{0,35}(?:limit|exceed|exhaust|used\s*up)|"
    r"(?:limit|maximum)[\s\w_-]{0,35}(?:exceed|reached|exhausted)", re.I)
TRANSIENT_RATE = re.compile(r"(?:rate|throttl|per[ -]second|per[ -]minute|too many requests)", re.I)


def quota_exhausted(code: int, message: str, headers: Any) -> bool:
    """Only confidently recognize key-level/daily quota, not burst throttling."""
    if code not in (400, 402, 403, 429):
        return False
    # An explicit server-side quota error code takes precedence even when
    # the generic HTTP message is "Too Many Requests".
    for name in ("x-error-code", "x-error-type", "x-quota-status"):
        v = str(headers.get(name, "")) if headers is not None else ""
        if re.search(r"quota[_ -]?(?:exceeded|exhausted)|out[_ -]?of[_ -]?credits", v, re.I):
            return True
    lower = message.lower()
    if TRANSIENT_RATE.search(lower) and not re.search(
        r"(?:daily|monthly|weekly|per[ -]day|per[ -]month|quota|credit|allowance)", lower
    ):
        return False
    return bool(PERMANENT_QUOTA.search(lower))


def parse_formula(formula: str) -> tuple[tuple[str, ...] | None, str]:
    """Extract a set of elements, excluding D/T isotopes and elemental substances.

    Any unrecognized symbol or formula syntax is rejected rather than
    silently interpreted as a complete chemical composition.
    """
    if not isinstance(formula, str) or not formula.strip():
        return None, "empty formula"
    v = html.unescape(formula.strip())
    # Detect isotope-labelled atoms before ordinary formula tokenization.
    if re.search(r"\[\s*\d{1,3}\s*[A-Z][a-z]?(?:\d+)?[+-]?\s*\]", v):
        return None, "isotope-labelled atom"
    if re.search(r"\^\{?\d{1,3}\}?\s*[A-Z][a-z]?", v):
        return None, "isotope-labelled atom"
    if re.search(r"[⁰¹²³⁴⁵⁶⁷⁸⁹]+[A-Z][a-z]?", v):
        return None, "isotope-labelled atom"
    if re.search(r"<sup[^>]*>\s*\d{1,3}\s*</sup>\s*[A-Z]", v, re.I):
        return None, "isotope-labelled atom"

    # Benign HTML, TeX-like formula counts and charge annotations.
    v = re.sub(r"<sup\b[^>]*>\s*(?:\d*[+\-]|[+\-]\d*)\s*</sup>", "", v, flags=re.I)
    v = re.sub(r"</?(?:sub|i|b)\b[^>]*>", "", v, flags=re.I)
    if "<" in v or ">" in v:
        return None, "unrecognized HTML"
    v = re.sub(r"_\{(\d+(?:\.\d+)?)\}", r"\1", v)
    v = re.sub(r"\^\{(?:\d*[+\-]|[+\-]\d*)\}", "", v)
    v = v.translate(SUB_SUP).replace("−", "-").replace("∙", "·").replace("•", "·").replace("⋅", "·")

    symbols: set[str] = set()
    opening: list[str] = []
    close = {")": "(", "]": "[", "}": "{"}
    pos = 0
    for m in TOKEN.finditer(v):
        if m.start() != pos:
            return None, "unknown formula text"
        token = m.group()
        if token in ("(", "[", "{"):
            opening.append(token)
        elif token in close:
            if not opening or opening.pop() != close[token]:
                return None, "unbalanced groups"
        elif token in {"D", "T"}:
            return None, "D/T hydrogen isotope"
        elif token[:1].isupper():
            if token not in ELEMENT_SET:
                return None, "unknown element/group"
            symbols.add(token)
        pos = m.end()
    if pos != len(v) or opening:
        return None, "unrecognized/unbalanced formula"
    if len(symbols) < 2:
        return None, "elemental substance or empty"
    return tuple(sorted(symbols)), "ok"


def retry_after_seconds(raw: str | None, attempt: int) -> float:
    if raw:
        try:
            return max(0.0, float(raw))
        except ValueError:
            try:
                d = email.utils.parsedate_to_datetime(raw)
                return max(0.0, (d - datetime.datetime.now(datetime.timezone.utc)).total_seconds())
            except (TypeError, ValueError, OverflowError):
                pass
    return min(45.0, 2.0 ** attempt)


class ChemSpider:
    def __init__(self, keys: list[str], *, interval: float = 0.6,
                 retries: int = 4, timeout: float = 40.0, session: Any = None):
        if not keys:
            raise ExtractionError("No API keys configured")
        self.keys = keys
        self.index = 0
        self.generation = 0
        self.interval = interval
        self.retries = retries
        self.timeout = timeout
        self.session = session or requests.Session()
        self.last = 0.0
        self.on_key_change: Callable[[], None] | None = None

    def rotate(self, reason: str) -> None:
        if self.index + 1 >= len(self.keys):
            raise ExtractionError(
                f"Key {self.index+1}/{len(self.keys)} rejected/at quota; no additional "
                f"authorized key available ({reason}). Checkpoint preserved."
            )
        old = self.index + 1
        self.index += 1
        self.generation += 1
        print(f"[API] {reason}; changing key {old} -> {self.index+1}/{len(self.keys)}", 
              file=sys.stderr, flush=True)
        if self.on_key_change:
            self.on_key_change()  # immediately persist new index, even mid-query

    def _safe_message(self, raw: str) -> str:
        """Extract useful server error text without printing credential strings."""
        try:
            decoded = json.loads(raw)
            if isinstance(decoded, dict):
                parts = [str(decoded.get(k, "")) for k in
                         ("code", "errorCode", "error", "title", "message", "detail", "description")]
                msg = " / ".join(x for x in parts if x and x != "None") or raw
            else:
                msg = raw
        except ValueError:
            msg = raw
        for k in self.keys:
            msg = msg.replace(k, "[REDACTED_KEY]")
        return " ".join(msg.split())[:220]

    def request(self, method: str, path: str, *, params=None, data=None) -> Any:
        attempts = 0
        is_existing_search = bool(QUERY_SCOPED_PATH.fullmatch(path))
        while True:
            remaining = self.interval - (time.monotonic() - self.last)
            if remaining > 0:
                time.sleep(remaining)
            try:
                reply = self.session.request(
                    method, BASE + path, params=params, json=data,
                    headers={"apikey": self.keys[self.index], "Accept": "application/json"},
                    timeout=self.timeout,
                )
                self.last = time.monotonic()
            except requests.RequestException as exc:
                if attempts >= self.retries:
                    raise ExtractionError(f"Network error on {path}: {exc}") from exc
                time.sleep(retry_after_seconds(None, attempts))
                attempts += 1
                continue
            if reply.ok:
                try:
                    return reply.json()
                except ValueError as exc:
                    raise ExtractionError(f"Non-JSON API response on {path}") from exc

            code = reply.status_code
            body = reply.text[:1500]
            info = self._safe_message(body)
            print(f"  [API] HTTP {code} {method} {path}; key {self.index+1}/{len(self.keys)}"
                  f"; response: {info or '(empty)'}", file=sys.stderr, flush=True)

            if quota_exhausted(code, body, reply.headers):
                self.rotate(f"explicit key quota exhaustion (HTTP {code})")
                attempts = 0
                if is_existing_search:
                    raise QueryNeedsRestart(
                        "Active filter query must be restarted after key change"
                    )
                continue

            # 401 is a credential failure. 403 Forbidden without a clear quota
            # message may be a key not authorized for this endpoint; test the
            # next authorized key rather than silently stopping on /filter/element.
            # This does not reinterpret HTTP 429 burst throttling as quota.
            if code in (401, 403):
                self.rotate(f"HTTP {code} credential/permission rejection on {path}")
                attempts = 0
                if is_existing_search:
                    raise QueryNeedsRestart(
                        "Active filter query must be restarted after key change"
                    )
                continue

            if code == 404 and is_existing_search:
                raise APIHTTPError(code, path)

            if code == 429 or code in TRANSIENT_HTTP:
                if attempts >= self.retries:
                    raise ExtractionError(
                        f"HTTP {code} persisted on {path} after {self.retries} "
                        "retries. It is not confirmed to be a key-specific quota "
                        "exhaustion; obey Retry-After or inspect the provider dashboard. "
                        "Checkpoint saved; no final output written."
                    )
                wait = retry_after_seconds(reply.headers.get("Retry-After"), attempts)
                if wait > 300:
                    raise ExtractionError(
                        f"HTTP {code} requests a {wait:.0f}s cooldown. "
                        "Retry after reset; checkpoint preserved."
                    )
                print(f"  [API] transient HTTP {code}; waiting {wait:.1f}s "
                      f"(attempt {attempts+1}/{self.retries})", flush=True)
                time.sleep(wait)
                attempts += 1
                continue

            raise ExtractionError(f"HTTP {code} on {path}: {info}")

    def start(self, required: tuple[str, ...], forbidden: tuple[str, ...]) -> str:
        if len(required) > MAX_INCLUDE or len(forbidden) > MAX_EXCLUDE:
            raise ExtractionError("Search exceeds ChemSpider include/exclude limits")
        body = {
            "includeElements": list(required), "excludeElements": list(forbidden),
            "options": {"includeAll": True, "complexity": "any", "isotopic": "any"},
            "orderBy": "recordId", "orderDirection": "ascending",
        }
        data = self.request("POST", "/filter/element", data=body)
        qid = data.get("queryId") if isinstance(data, dict) else None
        if not isinstance(qid, str) or not qid:
            raise ExtractionError(f"Unexpected filter response: {str(data)[:140]}")
        return qid

    def count(self, qid: str, poll: float, max_wait: float, start_gen: int) -> int:
        since = time.monotonic()
        next_heartbeat = since + 20
        while True:
            try:
                info = self.request("GET", f"/filter/{qid}/status")
            except ExtractionError:
                raise
            if self.generation != start_gen and isinstance(info, dict) and str(info.get("status", "")).lower() in {"notfound", "not found"}:
                raise QueryNeedsRestart("Query ID not shared between API keys")
            if not isinstance(info, dict):
                raise ExtractionError("Invalid search status format")
            status = str(info.get("status", "")).lower()
            if status == "complete":
                try:
                    n = int(info["count"])
                except (KeyError, TypeError, ValueError) as exc:
                    raise ExtractionError(f"Search completed but count missing: {info}") from exc
                if n < 0:
                    raise ExtractionError(f"Negative search count: {info}")
                return n
            if status in {"failed", "suspended", "notfound", "not found"}:
                if self.generation != start_gen and status in {"notfound", "not found"}:
                    raise QueryNeedsRestart("Search ID inaccessible after switching keys")
                raise ExtractionError(f"Search status: {status}")
            now = time.monotonic()
            if now - since > max_wait:
                raise ExtractionError("ChemSpider search timed out; no output written")
            if now >= next_heartbeat:
                print(f"  [API] search still processing (status={status}, waited {int(now-since)}s)",
                      flush=True)
                next_heartbeat = now + 20
            time.sleep(poll)

    def ids(self, qid: str, n: int, page: int, start_gen: int) -> tuple[list[int], bool]:
        ids: list[int] = []
        truncated = False
        for start in range(0, n, page):
            take = min(page, n-start)
            res = self.request("GET", f"/filter/{qid}/results", params={"start": start, "count": take})
            if isinstance(res, dict):
                values = res.get("results", res.get("recordIds"))
                truncated |= bool(res.get("limitedToMaxAllowed", False))
            elif isinstance(res, list):
                values = res
            else:
                raise ExtractionError("Unexpected ID results payload")
            if not isinstance(values, list):
                if self.generation != start_gen:
                    raise QueryNeedsRestart("Search ID not usable on the next key")
                raise ExtractionError("Missing results list")
            for item in values:
                rid = item.get("recordId", item.get("id")) if isinstance(item, dict) else item
                try:
                    ids.append(int(rid))
                except (TypeError, ValueError) as exc:
                    raise ExtractionError("Record result contains invalid ID") from exc
            if len(values) != take:
                truncated = True
                break
        return ids, truncated or len(ids) != n or len(set(ids)) != len(ids)

    def formulas(self, ids: list[int]) -> dict[int, str]:
        # ChemSpider /records/batch allows up to 100 IDs per request.
        res = self.request("POST", "/records/batch", data={"recordIds": ids, "fields": ["Formula"]})
        rows = res if isinstance(res, list) else (res.get("records", res.get("results")) if isinstance(res, dict) else None)
        if not isinstance(rows, list):
            raise ExtractionError(f"Unexpected batch details payload: {str(res)[:140]}")
        found: dict[int, str] = {}
        for row in rows:
            if not isinstance(row, dict):
                raise ExtractionError("Invalid batch record")
            rid = row.get("recordId", row.get("id"))
            try:
                rid = int(rid)
            except (TypeError, ValueError) as exc:
                raise ExtractionError(f"Missing record ID in batch: {row}") from exc
            if rid in found or rid not in ids:
                raise ExtractionError(f"Duplicate/unrequested record ID: {rid}")
            found[rid] = row.get("formula", row.get("Formula", "")) or ""
        if set(found) != set(ids):
            missing = set(ids) - set(found)
            raise ExtractionError(
                f"ChemSpider did not return {len(missing)} requested record details "
                f"(first missing ID: {min(missing)}); no result file written")
        return found


def query_ids(client: ChemSpider, required: tuple[str, ...], forbidden: tuple[str, ...],
              poll: float, max_wait: float, page: int, cap: int) -> tuple[int, list[int] | None]:
    """Return None for ids if the branch must be split."""
    # Restart search if a key switch invalidates its query ID.
    for retry in range(len(client.keys)+2):
        gen = client.generation
        qid = client.start(required, forbidden)
        gen = client.generation
        try:
            n = client.count(qid, poll, max_wait, gen)
            if n >= cap:
                return n, None
            ids, limited = client.ids(qid, n, min(page, cap), gen)
            return n, None if limited else ids
        except QueryNeedsRestart:
            if retry >= len(client.keys)+1:
                raise ExtractionError("Search must be restarted too often across API keys")
            continue
        except APIHTTPError as err:
            if client.generation != gen and err.status_code in (403, 404):
                print("[API] Query ID not shared across keys; restarting the filter", file=sys.stderr)
                continue
            raise
    raise ExtractionError("Could not finish query under available keys")


def split_branch(required: tuple[str, ...], forbidden: tuple[str, ...], max_order: int
                 ) -> list[tuple[tuple[str, ...], tuple[str, ...]]]:
    if len(forbidden) >= MAX_EXCLUDE:
        raise ExtractionError("Unable to split large query: 100 excluded elements already")
    candidate = next((x for x in SPLIT_ORDER if x not in required and x not in forbidden), None)
    if candidate is None:
        raise ExtractionError("Unable to partition the remaining ChemSpider records")
    branches: list[tuple[tuple[str, ...], tuple[str, ...]]] = []
    # Branch that includes the element is irrelevant when already >max_order.
    if len(required) < max_order and len(required) < MAX_INCLUDE:
        branches.append((tuple(sorted((*required, candidate))), forbidden))
    branches.append((required, tuple(sorted((*forbidden, candidate)))))
    return branches


def load_keys(path: str | None) -> list[str]:
    keys: list[str] = []
    if path:
        for line in Path(path).read_text(encoding="utf-8-sig").splitlines():
            val = line.strip()
            if val and not val.startswith("#"):
                keys.append(val)
    raw = os.getenv("CHEMSPIDER_API_KEYS", "")
    if raw:
        keys.extend(x.strip() for x in re.split(r"[,;\s]+", raw) if x.strip())
    if os.getenv("CHEMSPIDER_API_KEY", "").strip():
        keys.append(os.environ["CHEMSPIDER_API_KEY"].strip())
    return list(dict.fromkeys(keys))


def save_one_file(path: Path, sets: set[tuple[str, ...]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    # File output is atomic: no half-written data file on failure.
    tmp: Path | None = None
    try:
        with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", newline="\n",
                                         dir=path.parent, prefix=".chemspider_", suffix=".tmp",
                                         delete=False) as fp:
            tmp = Path(fp.name)
            for group in sorted(sets, key=lambda s: (len(s), s)):
                fp.write(",".join(group) + "\n")
        os.replace(tmp, path)
    finally:
        if tmp is not None and tmp.exists():
            tmp.unlink()



# Paper scope: 103 elements, H through Lr. Elements with Z >= 104 are
# rejected during curation, rather than silently treated as in-scope.
UNIVERSE = tuple(ELEMENTS[:103])
UNIVERSE_SET = frozenset(UNIVERSE)
PIVOT_ORDER = tuple(x for x in SPLIT_ORDER if x in UNIVERSE_SET)
assert len(UNIVERSE) == 103


def choose_partition(required: tuple[str, ...], forbidden: tuple[str, ...],
                     max_order: int) -> list[tuple[tuple[str, ...], tuple[str, ...]]]:
    """Partition into mutually exclusive contains/not-contains branches."""
    if len(forbidden) >= MAX_EXCLUDE:
        raise ExtractionError("100-exclusion limit reached: use exact probes")
    pivot = next((x for x in PIVOT_ORDER if x not in required and x not in forbidden), None)
    if pivot is None:
        raise ExtractionError("No more in-universe elements: use exact probes")
    children: list[tuple[tuple[str, ...], tuple[str, ...]]] = []
    if len(required) < max_order and len(required) < MAX_INCLUDE:
        children.append((tuple(sorted((*required, pivot))), forbidden))
    children.append((required, tuple(sorted((*forbidden, pivot)))))
    return children


def exact_candidates(required: tuple[str, ...], forbidden: tuple[str, ...],
                     max_order: int) -> list[tuple[str, ...]]:
    """All possible in-universe sets when no further useful split is available.

    This handles both (a) the 100-exclusions API ceiling and (b) a fully
    specified elemental set, e.g. five required + 98 forbidden = 103.
    Some such branches still match thousands of STOICHIOMETRIC variants.
    """
    possible = sorted(UNIVERSE_SET - set(forbidden))
    required_set = set(required)
    return [group for k in range(2, min(max_order, len(possible)) + 1)
            for group in combinations(possible, k) if required_set.issubset(group)]


def inspect_exact_candidate(client: ChemSpider, candidate: tuple[str, ...], *,
                            cap: int, page: int, batch: int, poll: float,
                            max_wait: float) -> bool:
    """Existence test using at most 100 excluded elements.

    If candidate size=2, 101 of the 103 would need exclusion; leave one
    unrelated element unexcluded, and inspect each returned formula.
    A positive, validated formula is sufficient. If capped before finding
    one, fail closed instead of treating absence as proved.
    """
    other = sorted(UNIVERSE_SET - set(candidate))
    if len(other) > MAX_EXCLUDE:
        # Prefer omitting a very rare heavy element, to reduce false matches.
        omitted = next((x for x in reversed(UNIVERSE) if x in other), other[-1])
        other.remove(omitted)
    forbidden = tuple(other)
    for _ in range(len(client.keys) + 2):
        gen = client.generation
        qid = client.start(candidate, forbidden)
        gen = client.generation
        try:
            n = client.count(qid, poll, max_wait, gen)
            if n == 0:
                return False
            checked = 0
            for offset in range(0, min(n, cap), page):
                take = min(page, min(n, cap) - offset)
                res = client.request("GET", f"/filter/{qid}/results",
                                     params={"start": offset, "count": take})
                if isinstance(res, dict):
                    values = res.get("results", res.get("recordIds"))
                    limited = bool(res.get("limitedToMaxAllowed", False))
                else:
                    values = res
                    limited = False
                if not isinstance(values, list) or len(values) != take:
                    raise ExtractionError(f"Incomplete candidate-ID page for {candidate!r}")
                record_ids: list[int] = []
                for entry in values:
                    rid = entry.get("recordId", entry.get("id")) if isinstance(entry, dict) else entry
                    record_ids.append(int(rid))
                if len(set(record_ids)) != len(record_ids):
                    raise ExtractionError("Duplicate record IDs inside an exact probe")
                for i in range(0, len(record_ids), batch):
                    records = client.formulas(record_ids[i:i + batch])
                    for formula in records.values():
                        checked += 1
                        elements, _reason = parse_formula(formula)
                        if elements == candidate:
                            return True
                if limited:
                    raise ExtractionError(f"API capped the exact probe for {candidate}; not safe to infer absence")
            if n >= cap or n > checked:
                raise ExtractionError(
                    f"Exact probe for {','.join(candidate)} has {n} matching records, "
                    f"but only {checked} could be inspected; presence cannot be decided. "
                    "Progress saved; do not use an incomplete result."
                )
            return False
        except QueryNeedsRestart:
            continue
        except APIHTTPError as err:
            if client.generation != gen and err.status_code in (403, 404):
                continue
            raise
    raise ExtractionError(f"Could not complete exact candidate probe for {candidate!r}")


def atomic_write_json(file: Path, payload: dict[str, Any]) -> None:
    file.parent.mkdir(parents=True, exist_ok=True)
    temp: str | None = None
    try:
        with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", newline="\n",
                                         dir=file.parent, prefix=".first90_",
                                         suffix=".tmp", delete=False) as fp:
            temp = fp.name
            json.dump(payload, fp, ensure_ascii=False, sort_keys=True)
        os.replace(temp, file)
    finally:
        if temp and os.path.exists(temp):
            os.unlink(temp)


def state_signature(element: str, max_order: int, cap: int) -> str:
    payload = {"target": element, "universe": UNIVERSE, "max_order": max_order,
               "query_cap": cap, "assignment": "single_element_all_partners_v1"}
    return hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()


def collect_one(client: ChemSpider, *, element: str, output: Path,
                checkpoint: Path, cap: int = 1000, page: int = 100,
                batch: int = 50, poll: float = 4.0, max_wait: float = 600.0,
                max_order: int = 10, max_searches: int = 100000,
                progress_every: int = 1, stop_after_branches: int | None = None,
                start_key: int | None = None) -> dict[str, Any]:
    """Collect all target-containing in-scope elemental sets, fail closed.

    Commit after each *fully handled branch*, not after each batch. If an API
    error or process interruption happens during a branch, the branch remains
    pending and will be reattempted. Final output is never written on failure.
    """
    if element not in UNIVERSE_SET:
        raise ExtractionError(f"Target {element!r} is outside the 103-element paper universe (H-Lr)")
    if output.exists():
        raise ExtractionError(f"Final output already exists: {output}. "
                              "Move it before starting a new collection.")
    signature = state_signature(element, max_order, cap)
    if checkpoint.exists():
        state = json.loads(checkpoint.read_text(encoding="utf-8"))
        if state.get("version") != 1 or state.get("signature") != signature:
            raise ExtractionError("Checkpoint is for a different target/configuration; "
                                  "do not use it here. Set --checkpoint to a new file.")
        pending = deque((tuple(x[0]), tuple(x[1])) for x in state["pending"])
        found = {tuple(x) for x in state["compositions"]}
        branches = int(state.get("branches", 0))
        probes = int(state.get("probes", 0))
        inspected = int(state.get("records_inspected", 0))
        skipped = Counter(state.get("ignored", {}))
        saved_key = int(state.get("key_index", 0))
        if not (0 <= saved_key < len(client.keys)) and start_key is None:
            raise ExtractionError("Saved key number exceeds current key list; "
                                  "restore the same keys file or use --start-key")
        client.index = saved_key if start_key is None else (start_key - 1)
        print(f"Resuming {element}: {branches} branches completed; "
              f"{len(pending)} pending; {len(found)} distinct compositions; "
              f"key {client.index + 1}/{len(client.keys)}", flush=True)
    else:
        pending = deque([((element,), tuple())])
        found = set()
        branches = probes = inspected = 0
        skipped = Counter()
        if start_key is not None:
            client.index = start_key - 1
        print(f"Starting collection for {element}, element universe H-Lr, "
              f"order 2-{max_order}", flush=True)
    if not (0 <= client.index < len(client.keys)):
        raise ExtractionError(f"--start-key must be between 1 and {len(client.keys)}")
    reqset = set(UNIVERSE_SET)

    def persist() -> None:
        atomic_write_json(checkpoint, {
            "version": 1, "signature": signature, "element": element,
            "compositions": [list(x) for x in sorted(found)],
            "pending": [[list(yes), list(no)] for yes, no in pending],
            "branches": branches, "probes": probes,
            "records_inspected": inspected, "ignored": dict(skipped),
            "key_index": client.index,
        })

    if not checkpoint.exists():
        persist()
    client.on_key_change = persist
    try:
        while pending:
            if branches >= max_searches:
                raise ExtractionError(f"Reached maximum of {max_searches} search branches; "
                                      f"checkpoint preserved at {checkpoint}")
            required, forbidden = pending[0]
            n, ids = query_ids(client, required, forbidden, poll, max_wait, page, cap)
            accepted: set[tuple[str, ...]] = set()
            branch_inspected = 0
            if ids is None:
                remaining = reqset - set(required) - set(forbidden)
                if len(forbidden) >= MAX_EXCLUDE or not remaining:
                    candidates = exact_candidates(required, forbidden, max_order)
                    if branches < 10 or branches % progress_every == 0:
                        print(f"  branch {branches+1}: {n} records (or capped); "
                              f"exact-set probing {len(candidates)} candidate(s)", flush=True)
                    # A cap can be caused by many stoichiometric records for a
                    # single elemental set. One confirmed true formula suffices.
                    # Missing/unverifiable candidates are NOT silently omitted.
                    for candidate in candidates:
                        if candidate in found:
                            continue
                        probes += 1
                        if inspect_exact_candidate(client, candidate, cap=cap, page=page,
                                                   batch=batch, poll=poll, max_wait=max_wait):
                            accepted.add(candidate)
                else:
                    children = choose_partition(required, forbidden, max_order)
                    pending.popleft()
                    pending.extendleft(reversed(children))
                    branches += 1
                    persist()
                    if branches <= 10 or branches % progress_every == 0:
                        print(f"  branch {branches}: {n} records (or capped); "
                              f"split into {len(children)}, pending={len(pending)}", flush=True)
                    if stop_after_branches is not None and branches >= stop_after_branches:
                        print(f"PAUSED: checkpoint saved: {checkpoint}", flush=True)
                        return {"paused": True, "compositions": found, "branches": branches}
                    continue
            else:
                for i in range(0, len(ids), batch):
                    details = client.formulas(ids[i:i+batch])
                    for formula in details.values():
                        branch_inspected += 1
                        group, reason = parse_formula(formula)
                        if group is None:
                            skipped[reason] += 1
                        elif len(group) > max_order:
                            skipped["more than max order"] += 1
                        elif not set(group).issubset(reqset):
                            skipped["outside 103-element universe"] += 1
                        elif element not in group or (set(group) & set(forbidden)) or not set(required).issubset(group):
                            skipped["formula/API filter mismatch"] += 1
                        else:
                            accepted.add(group)
            found.update(accepted)
            inspected += branch_inspected
            pending.popleft()
            branches += 1
            persist()
            if branches <= 10 or branches % progress_every == 0:
                print(f"  branch {branches}: {n} records; +{len(accepted)} branch sets; "
                      f"total={len(found)}, pending={len(pending)}", flush=True)
            if stop_after_branches is not None and branches >= stop_after_branches:
                print(f"PAUSED: checkpoint saved: {checkpoint}", flush=True)
                return {"paused": True, "compositions": found, "branches": branches}

        save_one_file(output, found)
        checkpoint.unlink(missing_ok=True)
        by_order = Counter(map(len, found))
        print(f"\nSUCCESS: {element}, {len(found)} distinct sets -> {output}")
        print(f"Completed branches: {branches}; exact probes: {probes}; "
              f"regular-branch records inspected: {inspected}")
        print("By element count:", dict(sorted(by_order.items())))
        if skipped:
            print("Rejected/filtered records:", dict(sorted(skipped.items())))
        if any(x in skipped for x in ("unknown formula text", "unknown element/group",
                                        "unrecognized/unbalanced formula", "unrecognized HTML",
                                        "formula/API filter mismatch")):
            print("WARNING: Some records could not be interpreted conclusively. "
                  "See curation counts before describing coverage as complete.", file=sys.stderr)
        return {"paused": False, "compositions": found, "branches": branches,
                "probes": probes, "ignored": skipped}
    except (ExtractionError, OSError, KeyboardInterrupt):
        persist()
        raise
    finally:
        client.on_key_change = None


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Independent single-element ChemSpider composition collector")
    p.add_argument("--element", default="Sc", help="target element, default Sc (H-Lr only)")
    p.add_argument("--keys-file", help="TXT with one authorized API key per line (or use CHEMSPIDER_API_KEYS env)")
    p.add_argument("--output", help="final TXT (default: <element>_compositions.txt)")
    p.add_argument("--checkpoint", help="resume JSON (default: <element>_compositions.progress.json)")
    p.add_argument("--max-order", type=int, default=10, help="highest number of distinct elements (default 10)")
    p.add_argument("--query-cap", type=int, default=1000, help="split filters at this many records; <=1000")
    p.add_argument("--batch-size", type=int, default=50, help="ChemSpider record batch size (1-100)")
    p.add_argument("--page-size", type=int, default=100)
    p.add_argument("--interval", type=float, default=0.6, help="minimum seconds between API calls")
    p.add_argument("--poll", type=float, default=4.0)
    p.add_argument("--max-wait", type=float, default=600.0)
    p.add_argument("--max-searches", type=int, default=100000)
    p.add_argument("--progress-every", type=int, default=1, help="print branch progress every N branches")
    p.add_argument("--start-key", type=int, default=None, help="1-based key index, overrides checkpoint's saved key")
    p.add_argument("--stop-after-branches", type=int, help="pause after this many completed branches (for testing resume)")
    p.add_argument("--export-partial", action="store_true", help="write current sets to a marked partial TXT, no API used")
    p.add_argument("--demo", action="store_true", help="offline formula-parsing examples, no API used")
    a = p.parse_args(argv)
    if not (2 <= a.max_order <= 10 and 2 <= a.query_cap <= 1000 and
            1 <= a.batch_size <= 100 and 1 <= a.page_size <= 1000 and
            a.interval >= 0 and a.poll > 0 and a.max_wait > 0 and
            a.max_searches > 0 and a.progress_every > 0):
        p.error("invalid query cap, max-order, rate or batch/page settings")
    if a.stop_after_branches is not None and a.stop_after_branches < 1:
        p.error("--stop-after-branches must be a positive integer")
    if a.start_key is not None and a.start_key < 1:
        p.error("--start-key must be a positive 1-based key number")
    a.element = a.element[:1].upper() + a.element[1:].lower()
    if a.element not in UNIVERSE_SET:
        p.error("--element must be one of the first 103 elements (H through Lr)")
    if not a.output:
        a.output = f"{a.element}_compositions.txt"
    if not a.checkpoint:
        a.checkpoint = f"{a.element}_compositions.progress.json"
    if Path(a.output).resolve() == Path(a.checkpoint).resolve():
        p.error("final output and checkpoint must be separate files")
    return a


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    if args.demo:
        samples = ["Sc", "Sc2", "Sc2O3", "ScO", "ScCl3", "Sc(NO3)3",
                   "ScD3", "ScT2", "ScTiO3", "Sc[2H]2"]
        for formula in samples:
            group, reason = parse_formula(formula)
            print(f"{formula:<15} -> {','.join(group) if group else '(ignored)'} [{reason}]")
        return 0
    try:
        if args.export_partial:
            cp = Path(args.checkpoint)
            if not cp.exists():
                raise ExtractionError(f"No checkpoint exists: {cp}")
            state = json.loads(cp.read_text(encoding="utf-8"))
            expected = state_signature(args.element, args.max_order, args.query_cap)
            if state.get("version") != 1 or state.get("signature") != expected:
                raise ExtractionError("Checkpoint does not match --element or collection parameters")
            partial = Path(args.output).with_suffix(".partial.txt")
            if partial.resolve() == Path(args.output).resolve():
                raise ExtractionError("Partial export cannot overwrite final output")
            save_one_file(partial, {tuple(x) for x in state["compositions"]})
            print(f"PARTIAL (not a complete dataset): {partial}")
            return 0
        keys = load_keys(args.keys_file)
        if not keys:
            raise ExtractionError("No API key supplied. Use --keys-file keys.txt, "
                                  "or CHEMSPIDER_API_KEYS environment variable")
        print(f"[API] Loaded {len(keys)} authorized key(s); never include key values in logs")
        client = ChemSpider(keys, interval=args.interval)
        result = collect_one(client, element=args.element, output=Path(args.output),
                             checkpoint=Path(args.checkpoint), cap=args.query_cap,
                             page=args.page_size, batch=args.batch_size, poll=args.poll,
                             max_wait=args.max_wait, max_order=args.max_order,
                             max_searches=args.max_searches,
                             progress_every=args.progress_every,
                             start_key=args.start_key,
                             stop_after_branches=args.stop_after_branches)
        return 0
    except (ExtractionError, OSError, ValueError, KeyError, requests.RequestException) as err:
        print(f"ERROR: {err}", file=sys.stderr)
        return 1
    except KeyboardInterrupt:
        print("Interrupted. Checkpoint preserved; rerun the same command to resume.", file=sys.stderr)
        return 130


if __name__ == "__main__":
    sys.exit(main())
