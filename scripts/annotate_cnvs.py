#!/usr/bin/env python3
"""Annotate CNV calls with the GeneBe and Franklin APIs (one request per CNV).

Usage:
    export CF_CLEARANCE='...'                      # Franklin Cloudflare cookie
    python3 annotate_cnvs.py sample_01.tsv         # -> sample_01.annotated.tsv

If any request fails, a flag file (<output>.failed.json) is left behind.
Run the SAME command again to retry only what is listed in it. The flag file is
removed once every variant is annotated by both APIs.

Franklin allows 15 requests per minute, so its requests (retries included) are
spaced about 4 seconds apart. Do not run several copies at the same time from
one IP address: each copy only counts its own requests.

Optional environment variables:
    CF_CLEARANCE         Value of Franklin's cf_clearance cookie
    FRANKLIN_USER_AGENT  Must match the browser that issued the cookie
    GENEBE_EMAIL         GeneBe account e-mail  } both needed for authenticated
    GENEBE_API_KEY       GeneBe API key         } (higher limit) access

Exit codes:
    0    every variant annotated by both APIs
    1    finished, but some annotations are missing (see the flag file)
    2    usage, input, or file error
    130  interrupted (progress is saved; run again to continue)

Requirements: Python 3.8+ and curl. No third-party Python packages.
"""

from __future__ import annotations
import argparse
import email.utils
import hashlib
import json
import logging
import os
import random
import shutil
import signal
import subprocess
import sys
import tempfile
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Callable, Dict, List, NamedTuple, Optional, Tuple
from urllib.parse import urlencode
import pandas as pd

LOG = logging.getLogger("annotate_cnvs")

FRANKLIN_URL = "https://franklin.genoox.com/api/sv/clingen_classify"
FRANKLIN_REFERER = "https://franklin.genoox.com/clinical-db/variant/sv/"
GENEBE_URL = "https://api.genebe.net/cloud/api-public/v1/cnvs"
DEFAULT_USER_AGENT = ("Mozilla/5.0 (X11; Ubuntu; Linux x86_64; rv:160.0) Gecko/20100101 Firefox/160.0")

FRANKLIN_FIELDS = ("classification", "genes", "score", "score_per_gene")
GENEBE_FIELDS = ("af_max_gnomad_similar", "classification_level", "criteria_classification", "cytoband", "genes_symbols", "score_classification")
API_COLUMNS = {"franklin": [f"franklin_{f}" for f in FRANKLIN_FIELDS], "genebe": [f"genebe_{f}" for f in GENEBE_FIELDS]}
ANNOTATION_COLUMNS = API_COLUMNS["franklin"] + API_COLUMNS["genebe"]

REQUIRED_COLUMNS = ("Chromosome", "Start", "End", "Type")
SV_TYPES = {"deletion": "DEL", "del": "DEL", "duplication": "DUP", "dup": "DUP"}
RETRYABLE_STATUS = {408, 425, 429}  # plus every 5xx
FLAG_VERSION = 1

FRANKLIN_REQUESTS_PER_MINUTE = 15
RATE_WINDOW = 60.0  # seconds
RATE_MARGIN = 0.1   # extra spacing per request, to absorb network timing jitter

Key = Tuple[str, str, str, str]  # (chr, start, end, type) exactly as in the input

class FatalError(Exception):
    """A problem that stops the whole run (bad input, unusable files, ...)."""

class ApiError(Exception):
    """A failed API request.

    retryable   -- worth trying again right now
    disable_api -- every further request to this API would fail too
    """

    def __init__(self, message: str, retryable: bool = True,
                 disable_api: bool = False, retry_after: Optional[float] = None,
                 status: Optional[int] = None):
        super().__init__(message)
        self.status = status
        self.retryable = retryable
        self.disable_api = disable_api
        self.retry_after = retry_after

class Variant(NamedTuple):
    line: int          # line number in the input file
    fields: List[str]  # original columns, untouched
    key: Key
    chrom: str         # without the "chr" prefix
    start: int
    end: int
    sv_type: str       # DEL or DUP

    @property
    def label(self) -> str:
        return f"chr{self.chrom}:{self.start}-{self.end} {self.sv_type}"

# Input / output
def read_tsv(path: Path) -> Tuple[List[str], List[Tuple[int, List[str]]]]:
    """Return (header, [(line_number, fields), ...]). Blank lines are skipped."""
    try:
        text = path.read_text(encoding="utf-8-sig")
    except (OSError, UnicodeDecodeError) as exc:
        raise FatalError(f"Cannot read {path}: {exc}") from exc

    # Split on newlines only; str.splitlines() also splits on exotic characters.
    lines = [(n, line.rstrip("\r")) for n, line in enumerate(text.split("\n"), 1)]
    lines = [(n, line) for n, line in lines if line.strip()]
    if not lines:
        raise FatalError(f"{path} is empty")

    header = lines[0][1].split("\t")
    rows = []
    for number, line in lines[1:]:
        fields = line.split("\t")
        if len(fields) != len(header):
            raise FatalError(
                f"{path}, line {number}: expected {len(header)} columns, "
                f"found {len(fields)}"
            )
        rows.append((number, fields))
    return header, rows

def load_variants(path: Path) -> Tuple[List[str], List[Variant]]:
    """Read and validate the whole input before any API request is made."""
    header, rows = read_tsv(path)

    missing = [c for c in REQUIRED_COLUMNS if c not in header]
    if missing:
        raise FatalError(f"Input is missing required column(s): {', '.join(missing)}")
    clashing = [c for c in ANNOTATION_COLUMNS if c in header]
    if clashing:
        raise FatalError(
            f"Input already has annotation column(s): {', '.join(clashing)}. "
            "Use the original, un-annotated TSV as input."
        )

    index = {c: header.index(c) for c in REQUIRED_COLUMNS}
    variants, problems = [], []
    for number, fields in rows:
        chrom_raw, start_raw, end_raw, type_raw = (fields[index[c]] for c in REQUIRED_COLUMNS)
        chrom = chrom_raw.strip()
        if chrom.lower().startswith("chr"):
            chrom = chrom[3:]
        sv_type = SV_TYPES.get(type_raw.strip().lower())
        try:
            start, end = int(start_raw), int(end_raw)
        except ValueError:
            problems.append(f"line {number}: start/end must be integers")
            continue
        if not chrom:
            problems.append(f"line {number}: empty chromosome")
        elif start < 0 or end <= start:
            problems.append(f"line {number}: invalid interval {start}-{end}")
        elif sv_type is None:
            problems.append(f"line {number}: unsupported CNV type {type_raw!r}")
        else:
            key = (chrom_raw, start_raw, end_raw, type_raw)
            variants.append(Variant(number, fields, key, chrom, start, end, sv_type))

    if problems:
        shown = "\n  ".join(problems[:20])
        more = f"\n  ... and {len(problems) - 20} more" if len(problems) > 20 else ""
        raise FatalError(f"Invalid input rows:\n  {shown}{more}")
    return header, variants

def atomic_write(path: Path, text: str) -> None:
    """Write via a temporary file so a crash never leaves a half-written file."""
    tmp = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    try:
        with open(tmp, "w", encoding="utf-8", newline="") as handle:
            handle.write(text)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(tmp, path)
    except OSError as exc:
        raise FatalError(f"Cannot write {path}: {exc}") from exc
    finally:
        if tmp.exists():
            tmp.unlink()

def write_output(path: Path, header: List[str], variants: List[Variant],
                 annotations: Dict[Key, Dict[str, str]]) -> None:
    lines = ["\t".join(header + ANNOTATION_COLUMNS)]
    for variant in variants:
        found = annotations.get(variant.key, {})
        lines.append("\t".join(variant.fields + [found.get(c, "") for c in ANNOTATION_COLUMNS]))
    atomic_write(path, "\n".join(lines) + "\n")

def read_previous_annotations(path: Path) -> Dict[Key, Dict[str, str]]:
    """Load annotations from an earlier (partial) output file."""
    header, rows = read_tsv(path)
    needed = list(REQUIRED_COLUMNS) + ANNOTATION_COLUMNS
    if any(c not in header for c in needed):
        raise FatalError(
            f"{path} does not look like an output of this script. "
            "Use --overwrite to start from scratch."
        )
    previous = {}
    for _, fields in rows:
        record = dict(zip(header, fields))
        key = tuple(record[c] for c in REQUIRED_COLUMNS)
        previous[key] = {c: record[c] for c in ANNOTATION_COLUMNS}
    return previous

# Flag file
def file_sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()

def write_flag(path: Path, meta: dict, variants: List[Variant],
               pending: Dict[Key, Dict[str, str]],
               failures: Optional[Dict[Key, int]] = None) -> None:
    """Save everything still missing; delete the flag file when nothing is."""
    if not pending:
        try:
            path.unlink()
        except FileNotFoundError:
            pass
        except OSError as exc:
            raise FatalError(f"Cannot remove flag file {path}: {exc}") from exc
        return

    items, seen = [], set()
    for variant in variants:
        if variant.key in pending and variant.key not in seen:
            seen.add(variant.key)
            items.append({
                "line": variant.line,
                **dict(zip(REQUIRED_COLUMNS, variant.key)),
                "failed_requests": (failures or {}).get(variant.key, 0),
                "missing": pending[variant.key],  # {api: reason}
            })
    document = {
        **meta,
        "updated": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "pending_variants": items,
    }
    atomic_write(path, json.dumps(document, indent=2) + "\n")

def read_flag(path: Path, meta: dict) -> Tuple[Dict[Key, Dict[str, str]], Dict[Key, int]]:
    hint = "Use --overwrite to start from scratch."
    try:
        document = json.loads(path.read_text(encoding="utf-8"))
        saved = {name: document[name] for name in ("version", "input_sha256", "genome")}
        pending, failures = {}, {}
        for item in document["pending_variants"]:
            missing = dict(item["missing"])
            if not missing or any(api not in API_COLUMNS for api in missing):
                raise ValueError("unknown or empty API list")
            key = tuple(item[c] for c in REQUIRED_COLUMNS)
            pending[key] = missing
            failures[key] = int(item.get("failed_requests", 0))
    except (OSError, ValueError, KeyError, TypeError) as exc:
        raise FatalError(f"Flag file {path} is unreadable or damaged ({exc!r}). {hint}") from exc

    if saved["version"] != meta["version"]:
        raise FatalError(f"Flag file {path} was made by an incompatible version. {hint}")
    if saved["input_sha256"] != meta["input_sha256"]:
        raise FatalError(f"The input file changed since {path} was written. {hint}")
    if saved["genome"] != meta["genome"]:
        raise FatalError(
            f"{path} was written for genome {saved['genome']}, "
            f"but this run uses {meta['genome']}. {hint}"
        )
    return pending, failures

# HTTP (through curl, so requests behave like the tested curl commands)
def curl_quote(value: str) -> str:
    if "\n" in value or "\r" in value:
        raise FatalError("Credentials must not contain line breaks")
    return '"' + value.replace("\\", "\\\\").replace('"', '\\"') + '"'

def parse_headers(raw: str) -> Dict[str, str]:
    """Headers of the final response (proxies may add earlier blocks)."""
    headers: Dict[str, str] = {}
    for line in raw.splitlines():
        if line.startswith("HTTP/"):
            headers = {}
        elif ":" in line:
            name, value = line.split(":", 1)
            headers[name.strip().lower()] = value.strip()
    return headers

def parse_retry_after(value: Optional[str]) -> Optional[float]:
    """Retry-After is either a number of seconds or an HTTP date."""
    if not value:
        return None
    try:
        return max(0.0, float(value))
    except ValueError:
        pass
    try:
        when = email.utils.parsedate_to_datetime(value)
        return max(0.0, (when - datetime.now(timezone.utc)).total_seconds())
    except (TypeError, ValueError):
        return None

def curl_json(url: str, timeout: float, headers: Optional[Dict[str, str]] = None,
              data: Optional[str] = None, secrets: Optional[Dict[str, str]] = None) -> dict:
    """Perform one request and return the decoded JSON body, or raise ApiError."""
    with tempfile.TemporaryDirectory(prefix="cnv_annot_") as tmp:
        body_path, header_path = Path(tmp, "body"), Path(tmp, "headers")
        command = [
            "curl", "--silent", "--show-error", "--compressed",
            "--connect-timeout", str(min(15.0, timeout)),
            "--max-time", str(timeout),
            "--output", str(body_path),
            "--dump-header", str(header_path),
            "--write-out", "%{http_code}",
            "--config", "-",  # secrets go through stdin, not the process list
        ]
        for name, value in (headers or {}).items():
            command += ["--header", f"{name}: {value}"]
        if data is not None:
            command += ["--data-raw", data]
        command.append(url)
        config = "".join(f"{k} = {curl_quote(v)}\n" for k, v in (secrets or {}).items())

        try:
            result = subprocess.run(
                command, input=config, capture_output=True, text=True,
                errors="replace", timeout=timeout + 10,
            )
        except subprocess.TimeoutExpired as exc:
            raise ApiError(f"timed out after {timeout:.0f}s") from exc
        except OSError as exc:
            raise ApiError(f"could not run curl: {exc}") from exc

        if result.returncode != 0:
            detail = result.stderr.strip() or f"exit code {result.returncode}"
            raise ApiError(f"network error: {detail}")

        try:
            status = int(result.stdout.strip())
            body = ""
            if body_path.exists():
                body = body_path.read_text(encoding="utf-8", errors="replace")
            reply = parse_headers(header_path.read_text(encoding="latin-1"))
        except (OSError, ValueError) as exc:
            raise ApiError(f"could not read curl result: {exc}") from exc

    snippet = " ".join(body.split())[:200]
    if reply.get("cf-mitigated") == "challenge" or "<title>Just a moment" in body:
        raise ApiError(
            f"HTTP {status}: blocked by a Cloudflare challenge "
            "(refresh CF_CLEARANCE and check the User-Agent)",
            retryable=False, disable_api=True,
        )
    if status in (401, 403):
        raise ApiError(
            f"HTTP {status}: access denied (check credentials/cookie or usage limits) {snippet}",
            retryable=False, disable_api=True,
        )
    if not 200 <= status < 300:
        raise ApiError(
            f"HTTP {status}: {snippet}",
            retryable=status in RETRYABLE_STATUS or status >= 500,
            retry_after=parse_retry_after(reply.get("retry-after")),
            status=status,
        )
    try:
        payload = json.loads(body)
    except ValueError as exc:
        raise ApiError(f"HTTP {status} but the body is not valid JSON: {snippet!r}") from exc
    if not isinstance(payload, dict):
        raise ApiError(f"unexpected JSON (not an object): {snippet}")
    return payload

# Response parsing
def clean(value) -> str:
    """Turn a JSON value into a single TSV-safe cell (null -> empty)."""
    if value is None:
        return ""
    if isinstance(value, list):
        text = ",".join(clean(v) for v in value)
    elif isinstance(value, dict):
        text = json.dumps(value, separators=(",", ":"))
    else:
        text = str(value)
    return text.replace("\t", " ").replace("\r", " ").replace("\n", " ")

def format_classification(value) -> str:
    return clean(value).replace("_", " ").title()

def format_cytoband(value) -> str:
    """'(5)(q13.2)' -> '5q13.2'"""
    return clean(value).replace("(", "").replace(")", "")

def format_score_per_gene(value) -> str:
    """{"SMN1": [1.0, "RECESSIVE"]} -> 'SMN1:1.0:RECESSIVE' (genes joined by ';')."""
    if not value:
        return ""
    if not isinstance(value, dict):
        return clean(value)
    entries = []
    for gene, details in value.items():
        parts = details if isinstance(details, list) else [details]
        entries.append(":".join([clean(gene)] + [clean(p) for p in parts]))
    return ";".join(entries)

def first_record(payload: dict, list_name: str, required: str) -> dict:
    """First item of payload[list_name], checked to contain a classification."""
    records = payload.get(list_name)
    if (not isinstance(records, list) or not records
            or not isinstance(records[0], dict) or records[0].get(required) is None):
        snippet = json.dumps(payload)[:200]
        raise ApiError(f"no usable '{list_name}[0].{required}' in response: {snippet}")
    return records[0]

def parse_franklin(payload: dict) -> Dict[str, str]:
    record = first_record(payload, "results", "classification")
    values = {f: clean(record.get(f)) for f in FRANKLIN_FIELDS}
    values["classification"] = format_classification(record.get("classification"))
    values["score_per_gene"] = format_score_per_gene(record.get("score_per_gene"))
    return {f"franklin_{f}": v for f, v in values.items()}

def parse_genebe(payload: dict) -> Dict[str, str]:
    record = first_record(payload, "cnvs", "classification_level")
    values = {f: clean(record.get(f)) for f in GENEBE_FIELDS}
    values["classification_level"] = format_classification(record.get("classification_level"))
    values["cytoband"] = format_cytoband(record.get("cytoband"))
    return {f"genebe_{f}": v for f, v in values.items()}

# API requests
def request_franklin(variant: Variant, args: argparse.Namespace) -> Dict[str, str]:
    body = {
        "variant": {
            "chrom": variant.chrom,
            "start": variant.start,
            "end": variant.end,
            "sv_type": variant.sv_type,
            "ci_pos": {"start": 0, "end": 0},
            "ci_end": {"start": 0, "end": 0},
            "reference_version": args.genome,
        },
        "is_versioned_request": False,
    }
    name = f"chr{variant.chrom}-{variant.start}-{variant.end}-{variant.sv_type}-{args.genome}"
    headers = {
        "Content-Type": "application/json",
        "Referer": FRANKLIN_REFERER + name,
        "User-Agent": args.franklin_user_agent,
    }
    cookie = os.environ.get("CF_CLEARANCE", "").strip()
    secrets = {"cookie": f"cf_clearance={cookie}"} if cookie else {}
    return parse_franklin(curl_json(
        args.franklin_url, args.timeout, headers=headers,
        data=json.dumps(body, separators=(",", ":")), secrets=secrets,
    ))

def request_genebe(variant: Variant, args: argparse.Namespace) -> Dict[str, str]:
    query = urlencode({
        "chr": variant.chrom,
        "start": variant.start,
        "end": variant.end,
        "svType": variant.sv_type,
        "omitAcmg": "False",
        "genome": args.genome,
    })
    user = os.environ.get("GENEBE_EMAIL", "").strip()
    key = os.environ.get("GENEBE_API_KEY", "").strip()
    secrets = {"user": f"{user}:{key}"} if user and key else {}
    return parse_genebe(curl_json(
        f"{args.genebe_url}?{query}", args.timeout,
        headers={"Accept": "application/json"}, secrets=secrets,
    ))

def filter_cnv_variants(input_path: str) -> pd.DataFrame:

    df = pd.read_csv(input_path, sep="\t", keep_default_na=False)

    if len(df) == 0:
        return df

    numeric_cols = ["franklin_score", "genebe_af_max_gnomad_similar", "genebe_score_classification"]

    for col in numeric_cols:
        df[col] = pd.to_numeric(df[col], errors="coerce")

    # 1. Whole-row case-insensitive check for "benign" (equivalent to tolower($0) !~ /benign/)
    row_has_benign = df.apply(lambda row: row.astype(str).str.contains("benign", case=False, regex=True).any(), axis=1)

    # 2. Score thresholds
    score_filter = (df["franklin_score"] >= 0) & (df["genebe_score_classification"] >= 0)

    # 3. Non-empty checks
    non_empty_filter = ((df["franklin_genes"].astype(str).str.strip() != "")
                        & (df["genebe_genes_symbols"].astype(str).str.strip() != ""))

    # 4. Exclude "HLA" in gene columns ($22 !~ /HLA/ and $15 !~ /HLA/)
    no_hla_filter = (~df["genebe_genes_symbols"].astype(str).str.contains("HLA", case=True, regex=True)
                     & ~df["franklin_genes"].astype(str).str.contains("HLA", case=True, regex=True))

    filtered_df = df[~row_has_benign & score_filter & non_empty_filter & no_hla_filter].copy()

    return filtered_df

class ApiClient:
    """Throttling, retries and a circuit breaker for one API."""

    def __init__(self, name: str,
                 request: Callable[[Variant, argparse.Namespace], Dict[str, str]],
                 args: argparse.Namespace, requests_per_minute: Optional[int] = None):
        self.name = name
        # Minimum seconds between the starts of two requests (0 = no rate limit).
        self.min_interval = (RATE_WINDOW / requests_per_minute + RATE_MARGIN
                             if requests_per_minute else 0.0)
        self.last_start = float("-inf")
        self.request = request
        self.args = args
        self.disabled_reason: Optional[str] = None
        self.consecutive_failures = 0
        self.last_end = float("-inf")

    def _disable(self, reason: str) -> None:
        self.disabled_reason = reason
        LOG.error("%s: no more requests in this run. %s", self.name, reason)

    def _throttle(self) -> None:
        """Wait until both the rate limit and --delay allow the next request."""
        ready = max(self.last_start + self.min_interval, self.last_end + self.args.delay)
        # Loop, because sleep() can return marginally early on some systems.
        while (wait := ready - time.monotonic()) > 0:
            time.sleep(wait)
        self.last_start = time.monotonic()

    def fetch(self, variant: Variant) -> Dict[str, str]:
        """Return annotation columns, or raise ApiError after all attempts."""
        attempts = self.args.max_attempts
        for attempt in range(1, attempts + 1):
            self._throttle()
            try:
                result = self.request(variant, self.args)
            except ApiError as exc:
                error = exc
            else:
                self.consecutive_failures = 0
                return result
            finally:
                self.last_end = time.monotonic()

            if error.disable_api:
                self._disable(str(error))
                raise error
            if error.retry_after is not None and error.retry_after > self.args.max_retry_after:
                self._disable(
                    f"Server asked to wait {error.retry_after:.0f}s "
                    "(probably a usage limit); run again later."
                )
                raise error
            if not error.retryable:
                # Specific to this variant, so it does not count against the API.
                LOG.warning("%s: %s failed, not retryable: %s", self.name, variant.label, error)
                raise error
            if attempt == attempts:
                break

            backoff = min(self.args.max_backoff, self.args.backoff * 2 ** (attempt - 1))
            backoff *= random.uniform(0.75, 1.25)  # jitter
            wait = max(backoff, error.retry_after or 0)
            if error.status == 429 and error.retry_after is None and self.min_interval:
                wait = max(wait, RATE_WINDOW)  # let the whole rate window expire
            LOG.warning("%s: %s attempt %d/%d failed: %s. Retrying in %.1fs",
                        self.name, variant.label, attempt, attempts, error, wait)
            time.sleep(wait)

        LOG.warning("%s: %s failed after %d attempt(s): %s",
                    self.name, variant.label, attempts, error)
        self.consecutive_failures += 1
        if self.consecutive_failures >= self.args.max_consecutive_failures:
            self._disable(
                f"{self.consecutive_failures} variants in a row failed; "
                "the API looks unavailable."
            )
        raise error

# Main workflow
def run(args: argparse.Namespace) -> int:
    if shutil.which("curl") is None:
        raise FatalError("curl was not found on PATH")

    input_path: Path = args.input
    output_path: Path = getattr(args, "output", None)
    flag_path: Path = (getattr(args, "flag_file", None)
                       or output_path.with_name(f"{output_path.stem}.failed.json"))

    if len({p.resolve() for p in (input_path, output_path, flag_path)}) != 3:
        raise FatalError("Input, output and flag file must be three different files")

    header, variants = load_variants(input_path)
    if not output_path.parent.is_dir():
        raise FatalError(f"Output directory does not exist: {output_path.parent}")
    meta = {
        "version": FLAG_VERSION,
        "input": str(input_path.resolve()),
        "input_sha256": file_sha256(input_path),
        "output": str(output_path.resolve()),
        "genome": args.genome,
    }

    # Decide between a fresh run and a retry run.
    if flag_path.exists() and not args.overwrite:
        pending, failures = read_flag(flag_path, meta)
        if output_path.exists():
            annotations = read_previous_annotations(output_path)
        else:
            annotations = {}
            LOG.warning("%s is missing; every CNV will be requested again", output_path)
        # Anything that is no longer in the output has to be requested again.
        for variant in variants:
            if variant.key not in annotations:
                pending[variant.key] = {api: "not in previous output" for api in API_COLUMNS}
        LOG.info("Retry run: %d variant(s) listed in %s", len(pending), flag_path)
    else:
        if output_path.exists() and not args.overwrite:
            raise FatalError(
                f"{output_path} already exists and there is no flag file, so there is "
                "nothing to retry. Use --overwrite to annotate everything again."
            )
        annotations, failures = {}, {}
        pending = {v.key: {api: "not requested yet" for api in API_COLUMNS} for v in variants}
        LOG.info("New run: %d CNV(s) from %s", len(variants), input_path)
        # Remove a stale flag file first: it must never describe the new output.
        write_flag(flag_path, meta, variants, {})

    # Checkpoint before the first request, so even a hard kill can be resumed.
    write_flag(flag_path, meta, variants, pending, failures)
    write_output(output_path, header, variants, annotations)

    clients = [
        ApiClient("franklin", request_franklin, args, args.franklin_rpm),
        ApiClient("genebe", request_genebe, args),
    ]
    # One entry per distinct CNV: identical input rows share one request.
    todo = list({v.key: v for v in variants if v.key in pending}.values())
    # CNVs that failed before go last, so they cannot trip the circuit breaker
    # on every run and starve the ones that were never tried.
    todo.sort(key=lambda v: failures.get(v.key, 0))

    franklin_calls = sum("franklin" in pending[v.key] for v in todo)
    if franklin_calls > 1:
        minutes = (franklin_calls - 1) * clients[0].min_interval / 60
        LOG.info("Franklin limit of %d requests/minute: expect at ~ %.1f minute(s)",
                 args.franklin_rpm, minutes)

    for number, variant in enumerate(todo, 1):
        if all(c.disabled_reason for c in clients if c.name in pending[variant.key]):
            for client in clients:
                if client.name in pending[variant.key]:
                    pending[variant.key][client.name] = f"skipped: {client.disabled_reason}"
            continue

        for client in clients:
            missing = pending.get(variant.key, {})
            if client.name not in missing:
                continue  # already annotated by this API
            if client.disabled_reason:
                missing[client.name] = f"skipped: {client.disabled_reason}"
                continue
            try:
                result = client.fetch(variant)
            except ApiError as exc:
                missing[client.name] = str(exc)
                if not exc.disable_api:
                    failures[variant.key] = failures.get(variant.key, 0) + 1
            else:
                annotations.setdefault(variant.key, {}).update(result)
                del missing[client.name]
                if not missing:
                    del pending[variant.key]
            # Output first: if we die in between, the request is simply repeated.
            write_output(output_path, header, variants, annotations)
            write_flag(flag_path, meta, variants, pending, failures)

    write_flag(flag_path, meta, variants, pending, failures)  # saves "skipped" reasons

    # filtered_cnvs = filter_cnv_variants(output_path)
    # filtered_cnvs.to_csv(output_path.with_name(f"{output_path.stem}.filtered.tsv"), sep="\t", index=False)

    LOG.info("Annotations complete.\n")
    total = len({v.key for v in variants})
    for api in API_COLUMNS:
        failed = sum(api in missing for missing in pending.values())
        LOG.info("%-8s %d/%d CNV(s) annotated", api, total - failed, total)
    LOG.info("Output: %s", output_path)
    if pending:
        LOG.warning("%d CNV(s) incomplete. Flag file: %s", len(pending), flag_path)
        LOG.warning("Run the same command again to retry only the missing annotations.")

    return 0

def positive_int(text: str) -> int:
    value = int(text)
    if value < 1:
        raise argparse.ArgumentTypeError("must be at least 1")
    return value

def non_negative(text: str) -> float:
    value = float(text)
    if not 0 <= value < float("inf"):
        raise argparse.ArgumentTypeError("must be a number >= 0")
    return value

def positive(text: str) -> float:
    value = non_negative(text)
    if value == 0:
        raise argparse.ArgumentTypeError("must be greater than 0")
    return value

def parse_args(argv: Optional[List[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Annotate CNVs with the Franklin and GeneBe APIs.",
                                     epilog="Run the same command again to retry failed annotations.",
                                     formatter_class=argparse.ArgumentDefaultsHelpFormatter)

    parser.add_argument("--input", type=Path, help="input TSV (needs chr, start, end, type)")
    parser.add_argument("--output", type=Path, help="output TSV")
    parser.add_argument("--flag-file", type=Path, help="flag file (i.e. <output>.failed.json)", default=argparse.SUPPRESS)
    parser.add_argument("--overwrite", action="store_true", help="ignore earlier output and flag file; annotate everything again")
    parser.add_argument("--genome", default="hg38", choices=["hg38", "hg19"], help="reference genome of the coordinates")

    net = parser.add_argument_group("network and retry settings")
    net.add_argument("--max-attempts", type=positive_int, default=4, help="attempts per API per CNV")
    net.add_argument("--timeout", type=positive, default=60, help="seconds per request")
    net.add_argument("--delay", type=non_negative, default=1.0, help="minimum pause between requests to the same API, in seconds")
    net.add_argument("--franklin-rpm", type=positive_int, default=FRANKLIN_REQUESTS_PER_MINUTE, help="maximum Franklin requests per minute, retries included")
    net.add_argument("--backoff", type=non_negative, default=2.0, help="first retry wait in seconds; doubles each time")
    net.add_argument("--max-backoff", type=non_negative, default=60.0, help="upper limit for the doubling wait")
    net.add_argument("--max-retry-after", type=non_negative, default=120.0, help="stop using an API if it asks to wait longer than this")
    net.add_argument("--max-consecutive-failures", type=positive_int, default=3, help="stop using an API after this many CNVs in a row fail")
    net.add_argument("--franklin-user-agent", default=os.environ.get("FRANKLIN_USER_AGENT") or DEFAULT_USER_AGENT, help="User-Agent sent to Franklin")
    net.add_argument("--franklin-url", default=FRANKLIN_URL, help="Franklin endpoint")
    net.add_argument("--genebe-url", default=GENEBE_URL, help="GeneBe endpoint")

    parser.add_argument("-v", "--verbose", action="store_true", help="debug logging")
    return parser.parse_args(argv)

def raise_interrupt(signum, frame):
    raise KeyboardInterrupt

def main(argv: Optional[List[str]] = None) -> int:
    args = parse_args(argv)
    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="%(asctime)s %(levelname)-7s %(message)s",
        datefmt="%H:%M:%S",
    )
    signal.signal(signal.SIGTERM, raise_interrupt)  # e.g. job schedulers
    try:
        return run(args)
    except FatalError as exc:
        LOG.error("%s", exc)
        return 2
    except OSError as exc:
        LOG.error("File error: %s", exc)
        return 2
    except KeyboardInterrupt:
        LOG.error("Interrupted. Progress is saved; run the same command to continue.")
        return 130

if __name__ == "__main__":
    sys.exit(main())