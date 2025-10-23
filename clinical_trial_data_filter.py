# ClinicalTrials.gov Phase 3 tracker + Orphan-status enrichment (Colab-ready)
# - Pulls Phase 3 trials from ct.gov v2 API
# - Adds interventions, ticks, filters (active/no-results/FDA-regulated/etc.)
# - Tags Orphan (FDA) by matching against FDA OOPD orphan list (optional)
# - Works out-of-the-box with a seed map if you don't provide the FDA CSV
# -------------------------------------------------------------------------

import os, io, re, sys, json, math, time, requests
import pandas as pd
from datetime import datetime

# =========================
# CONFIG — tweak to taste
# =========================
US_ONLY = False                         # True = restrict to U.S. sites
ACTIVE_ONLY = True                      # True = only recruiting/active/enrolling-by-invitation
MONTHS_AHEAD = 3                        # primary completion within next N months
CONDITION_KEYWORD = None                # e.g. "glioblastoma" or None
PAGE_SIZE = 100                         # API max is 100
PAGE_LIMIT = None                       # e.g. 10 for testing; None = all pages
NO_RESULTS_ONLY = True                  # True = keep only trials with no results posted

# FDA flag filters
FILTER_FDA_DRUG = True                  # True/False/None
FILTER_FDA_DEVICE = None                # True/False/None

# Orphan status sources
# - "none": use only the built-in SEED map (no CSV)
# - "upload": pop a Colab file uploader to upload FDA CSV
# - "url": download FDA CSV from ORPHAN_CSV_URL
ORPHAN_LOAD_MODE = "none"               # "none" | "upload" | "url"
ORPHAN_CSV_URL = ""                     # paste FDA OOPD CSV/Excel direct link if using mode "url"

# Optional: keep only orphan-tagged rows
ONLY_ORPHAN = False

# Output verbosity & display
VERBOSE = False
DISPLAY_ROWS = 100                      # None = pandas default; int to force
SAVE_PREFIX = "phase3_tracker"

# Map sponsors to tickers (extend as you wish)
SPONSOR_TICKERS = {
    "BioMarin Pharmaceutical": "BMRN",
    "Pfizer": "PFE",
    "Eli Lilly and Company": "LLY",
    "AstraZeneca": "AZN",
    "Roche": "ROG.SW",
    "Novartis Pharmaceuticals": "NVS",
    "Merck Sharp & Dohme LLC": "MRK",
    "Merck KGaA, Darmstadt, Germany": "MRK.DE",
    "Regeneron Pharmaceuticals": "REGN",
    "Vertex Pharmaceuticals Incorporated": "VRTX",
    "Gilead Sciences": "GILD",
    "Bristol-Myers Squibb": "BMY",
    "Johnson & Johnson": "JNJ",
    "MoonLake Immunotherapeutics AG": "MLTX",
}
ACTIVE_STATUSES = {"RECRUITING", "ACTIVE_NOT_RECRUITING", "ENROLLING_BY_INVITATION"}

# Seed orphan map so the script is useful even without the FDA CSV
# Key = normalized drug name; Value = set of normalized disease keywords (optional)
SEED_ORPHAN_MAP = {
    "vosoritide": {"achondroplasia", "hypochondroplasia"},
    "elosulfase alfa": {"mps iv", "morquio a"},
    "valoctocogene roxaparvovec": {"hemophilia a"},
    "sebelipase alfa": {"lysosomal acid lipase deficiency", "wolman", "cesd"},
    "cerliponase alfa": {"cln2", "batten disease"},
    "burosumab": {"xlh", "x-linked hypophosphatemia", "tumor-induced osteomalacia"},
}

# =========================
# Helpers
# =========================
def _norm(s: str) -> str:
    if not s:
        return ""
    s = s.lower()
    s = re.sub(r"[^a-z0-9\s\-\+]", " ", s)
    s = re.sub(r"\s+", " ", s).strip()
    return s

def _first_nonempty(seq):
    for x in seq:
        if x:
            return x
    return None

def safe_date(d: str):
    """Parse ClinicalTrials.gov date strings ('YYYY', 'YYYY-MM', 'YYYY-MM-DD')."""
    return pd.to_datetime(d, errors="coerce")

def sponsor_to_ticker(name: str):
    if not name:
        return None
    if name in SPONSOR_TICKERS:
        return SPONSOR_TICKERS[name]
    # loose contains
    for k, v in SPONSOR_TICKERS.items():
        if k.lower() in name.lower():
            return v
    return None

def load_orphan_table_from_upload():
    """Colab file picker; returns a tidy df or empty df if not in Colab or no file."""
    try:
        from google.colab import files  # type: ignore
    except Exception:
        print("Colab upload not available; falling back to empty orphan table.")
        return pd.DataFrame(columns=["drug_norm", "indication_norm", "designation_date", "source"])
    print("Please upload the FDA Orphan CSV (e.g., OOPD designations).")
    uploads = files.upload()
    if not uploads:
        print("No file uploaded; continuing without FDA table.")
        return pd.DataFrame(columns=["drug_norm", "indication_norm", "designation_date", "source"])
    # take the first uploaded file
    name, content = next(iter(uploads.items()))
    buf = io.BytesIO(content)
    try:
        raw = pd.read_csv(buf)
    except Exception:
        buf.seek(0)
        raw = pd.read_excel(buf)
    return _tidy_orphan_table(raw)

def load_orphan_table_from_url(url: str):
    if not url:
        print("No ORPHAN_CSV_URL provided; continuing without FDA table.")
        return pd.DataFrame(columns=["drug_norm", "indication_norm", "designation_date", "source"])
    r = requests.get(url, timeout=60)
    r.raise_for_status()
    content = r.content
    # Try CSV then Excel
    try:
        raw = pd.read_csv(io.BytesIO(content))
    except Exception:
        raw = pd.read_excel(io.BytesIO(content))
    return _tidy_orphan_table(raw)

def _tidy_orphan_table(raw: pd.DataFrame) -> pd.DataFrame:
    """Normalize a variety of common FDA OOPD column names into a standard shape."""
    if raw is None or raw.empty:
        return pd.DataFrame(columns=["drug_norm", "indication_norm", "designation_date", "source"])
    # Candidate columns observed across OOPD exports
    name_candidates = [
        "Generic Name","Generic name","Generic_Name","GENERIC_NAME",
        "Trade Name","Trade name","Trade_Name","TRADE_NAME",
        "Product Name","Product name","PRODUCT_NAME"
    ]
    ind_candidates = [
        "Designation","Orphan Designation","Proposed Indication","Indication",
        "Approved Labeled Indication","Indication Description"
    ]
    date_candidates = [
        "Designation Date","Designation_Date","DESIGNATION_DATE","Designation date"
    ]
    def pick(cols):
        for c in cols:
            if c in raw.columns:
                return c
        return None
    c_name_generic = pick(["Generic Name","Generic name","Generic_Name","GENERIC_NAME","Product Name","PRODUCT_NAME"])
    c_name_trade   = pick(["Trade Name","Trade name","Trade_Name","TRADE_NAME"])
    c_ind          = pick(ind_candidates)
    c_date         = pick(date_candidates)

    drug_series = raw[[c for c in [c_name_generic, c_name_trade] if c]] \
                    .astype(str).apply(lambda r: _first_nonempty(r.values), axis=1)
    ind_series  = raw[c_ind].astype(str) if c_ind in raw.columns else ""
    date_series = pd.to_datetime(raw[c_date], errors="coerce") if c_date in raw.columns else pd.NaT

    df = pd.DataFrame({
        "drug_norm": drug_series.map(_norm),
        "indication_norm": ind_series.map(_norm),
        "designation_date": date_series,
        "source": "FDA-OOPD"
    }).dropna(subset=["drug_norm"])
    df = df[df["drug_norm"] != ""]
    return df

def load_orphan_table(mode: str, url: str = "") -> pd.DataFrame:
    try:
        if mode == "upload":
            return load_orphan_table_from_upload()
        elif mode == "url":
            return load_orphan_table_from_url(url)
        else:
            return pd.DataFrame(columns=["drug_norm", "indication_norm", "designation_date", "source"])
    except Exception as e:
        print(f"[WARN] Failed to load orphan table: {e}")
        return pd.DataFrame(columns=["drug_norm", "indication_norm", "designation_date", "source"])

def orphan_lookup(drug_names, condition_text, orphan_df):
    """
    Return (is_orphan, match_drug, match_indication, designation_date, source).
    Strategy:
      1) Normalize intervention names and conditions.
      2) Try table-driven matches (contains both ways), prefer rows whose indication overlaps conditions.
      3) Fall back to SEED_ORPHAN_MAP.
    """
    cond_norm = _norm(condition_text or "")
    norm_drugs = [_norm(d) for d in (drug_names or []) if d]

    # (1) Table-driven matches
    if orphan_df is not None and not orphan_df.empty:
        for d in norm_drugs:
            # orphan name contains d OR d contains orphan name
            hits = orphan_df[orphan_df["drug_norm"].str.contains(re.escape(d), na=False)]
            if len(hits) == 0:
                hits = orphan_df[orphan_df["drug_norm"].apply(lambda x: d in x)]
            if len(hits):
                # prefer indication overlap when conditions present
                if cond_norm:
                    tokens = set(cond_norm.split())
                    hits2 = hits[hits["indication_norm"].apply(lambda x: any(tok in x for tok in tokens))]
                    if len(hits2):
                        hits = hits2
                row = hits.sort_values("designation_date").iloc[-1]  # most recent
                return True, d, row.get("indication_norm",""), row.get("designation_date", pd.NaT), row.get("source","FDA-OOPD")

    # (2) Seed fallback
    for d in norm_drugs:
        if d in SEED_ORPHAN_MAP:
            inds = SEED_ORPHAN_MAP[d]
            if not inds:
                return True, d, "", pd.NaT, "SEED"
            if cond_norm and any(k in cond_norm for k in inds):
                return True, d, _first_nonempty(list(inds)), pd.NaT, "SEED"
            return True, d, "", pd.NaT, "SEED"

    return False, None, None, pd.NaT, None

def split_interventions(val):
    if not isinstance(val, str) or not val.strip():
        return []
    return [x.strip() for x in val.split(",") if x.strip()]

# =========================
# Build API params
# =========================
base_url = "https://clinicaltrials.gov/api/v2/studies"

phase_query = 'AREA[Phase]("Phase 3")'
if CONDITION_KEYWORD:
    query_term = f'{CONDITION_KEYWORD} AND {phase_query}'
else:
    query_term = phase_query

params = {
    "query.term": query_term,
    "sort": "LastUpdatePostDate:desc",
    "pageSize": PAGE_SIZE,
    "countTotal": "true"
}
if US_ONLY:
    params["filter.advanced"] = "AREA[LocationCountry]United States"

# =========================
# Fetch all pages
# =========================
all_rows = []
pages = 0
next_params = params.copy()

while True:
    r = requests.get(base_url, params=next_params, timeout=60)
    r.raise_for_status()
    data = r.json()

    for s in data.get("studies", []):
        ps = s.get("protocolSection", {}) or {}
        idmod = ps.get("identificationModule", {}) or {}
        stat  = ps.get("statusModule", {}) or {}
        conds = ps.get("conditionsModule", {}) or {}
        sponsor_mod = ps.get("sponsorCollaboratorsModule", {}) or {}
        oversight = ps.get("oversightModule", {}) or {}
        arms_mod = ps.get("armsInterventionsModule", {}) or {}

        has_results = s.get("resultsSection") is not None

        lead_sponsor = (sponsor_mod.get("leadSponsor") or {}).get("name")
        primary_date = (stat.get("primaryCompletionDateStruct") or {}).get("date")
        primary_type = (stat.get("primaryCompletionDateStruct") or {}).get("type")
        last_upd     = (stat.get("lastUpdatePostDateStruct") or {}).get("date")

        fda_drug   = oversight.get("isFdaRegulatedDrug")
        fda_device = oversight.get("isFdaRegulatedDevice")

        # interventions
        interventions = []
        for itv in arms_mod.get("interventions", []) or []:
            nm = (itv or {}).get("name")
            if nm:
                interventions.append(nm)
        intervs_str = ", ".join(sorted(set(interventions))) if interventions else None

        all_rows.append({
            "NCT ID": idmod.get("nctId"),
            "Title": idmod.get("officialTitle"),
            "Sponsor": lead_sponsor,
            "Ticker": sponsor_to_ticker(lead_sponsor),
            "Status": stat.get("overallStatus"),
            "Primary Completion Date": primary_date,
            "Primary Date Type": primary_type,
            "Last Update": last_upd,
            "Conditions": ", ".join(conds.get("conditions", [])),
            "Interventions": intervs_str,
            "FDA-Regulated Drug": fda_drug,
            "FDA-Regulated Device": fda_device,
            "Has Results": has_results,
        })

    pages += 1
    if VERBOSE:
        batch = len(data.get("studies", []))
        total = data.get("totalCount")
        msg = f"Fetched page {pages} | batch {batch} | collected {len(all_rows)}"
        if pages == 1 and total is not None:
            msg += f" | totalCount={total}"
        print(msg)

    if PAGE_LIMIT and pages >= PAGE_LIMIT:
        if VERBOSE:
            print(f"Stopped early at PAGE_LIMIT={PAGE_LIMIT}.")
        break

    token = data.get("nextPageToken")
    if not token:
        break
    next_params["pageToken"] = token

df = pd.DataFrame(all_rows)

# =========================
# Orphan status enrichment
# =========================
orphan_df = load_orphan_table(ORPHAN_LOAD_MODE, ORPHAN_CSV_URL)

orphan_cols = ["Orphan (FDA)", "Orphan Match Drug", "Orphan Match Indication",
               "Orphan Designation Date", "Orphan Source"]
for c in orphan_cols:
    df[c] = None

for idx, row in df.iterrows():
    is_orphan, mdrug, mind, mdate, msrc = orphan_lookup(
        split_interventions(row.get("Interventions")),
        row.get("Conditions"),
        orphan_df
    )
    df.at[idx, "Orphan (FDA)"] = bool(is_orphan)
    df.at[idx, "Orphan Match Drug"] = mdrug
    df.at[idx, "Orphan Match Indication"] = mind
    df.at[idx, "Orphan Designation Date"] = mdate
    df.at[idx, "Orphan Source"] = msrc

# =========================
# Clean / filter
# =========================
if ACTIVE_ONLY:
    df = df[df["Status"].isin(ACTIVE_STATUSES)]

if NO_RESULTS_ONLY:
    df = df[df["Has Results"] == False]

if FILTER_FDA_DRUG is not None:
    df = df[df["FDA-Regulated Drug"] == FILTER_FDA_DRUG]

if FILTER_FDA_DEVICE is not None:
    df = df[df["FDA-Regulated Device"] == FILTER_FDA_DEVICE]

# Date window (primary completion)
df["Primary Completion Date"] = df["Primary Completion Date"].apply(safe_date)
today = pd.Timestamp.today().normalize()
cutoff = today + pd.DateOffset(months=MONTHS_AHEAD)
df = df[df["Primary Completion Date"].between(today, cutoff, inclusive="both")]

if ONLY_ORPHAN:
    df = df[df["Orphan (FDA)"] == True]

# Sort soonest first
df = df.sort_values(["Primary Completion Date", "Last Update"], ascending=[True, False]).reset_index(drop=True)

# =========================
# Save & display
# =========================
stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
out_csv = f"{SAVE_PREFIX}_P3_{'US' if US_ONLY else 'Global'}_{'active' if ACTIVE_ONLY else 'all'}_{MONTHS_AHEAD}mo_{stamp}.csv"
df.to_csv(out_csv, index=False)

if DISPLAY_ROWS is not None:
    pd.set_option("display.max_rows", DISPLAY_ROWS)

print(f"\nRows: {len(df)} | Saved: {out_csv}")
print("Columns:", list(df.columns))
df.head(DISPLAY_ROWS if DISPLAY_ROWS else 10)
