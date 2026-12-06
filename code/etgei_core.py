"""
ETGEI-D : Energy Transition Gains Erosion Index and its decomposition

For each country-year the clean-power drawdown from the previous peak is split EXACTLY into
four additive parts (percentage points of the clean share):

    DD_t = X_p - X_t = W_t + O_t + D_t + S_t

    W  resource / weather   : hydro and wind output above/below their normalised level
    O  nuclear availability : nuclear output above/below its normalised level (outages, not closures)
    D  demand dilution      : change in total generation (Shapley part of the normalised share)
    S  structural           : change in normalised clean generation (capacity built or retired)

X   = 100 * Clean / Total                         (Ember, domestic generation)
X^N = 100 * (Clean - dev_hydro - dev_wind - dev_nuc) / Total      weather/availability-normalised share
dev = actual - normalised generation, normalised with the EU Renewable Energy Directive rule
      (Directive 2009/28/EC and (EU) 2018/2001, Annex II):
        hydro : Q^N_N = C_N * (1/15) * sum_{i=N-14..N} Q_i / C_i
        wind  : Q^N_N = (C_N + C_{N-1})/2 * sum_{i=N-4..N} Q_i / sum_{j=N-4..N} (C_j + C_{j-1})/2
      Nuclear is normalised with the wind formula (extension; not in the Directive).
ETGEI-WN = running-peak drawdown of X^N (weather-normalised drawdown).

Standalone:  python code/etgei_core.py <root_dir> [output_dir]
        reads <root_dir>/data/raw/ember_yearly.csv and writes the index to output_dir
        (default <root_dir>/results/01_index). Also imported by 01_build_data.py.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(".")
RAW = ROOT / "data" / "raw" / "ember_yearly.csv"
OUT = Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT / "results" / "01_index"
FIG = OUT / "figures"
FIG.mkdir(parents=True, exist_ok=True)

METHOD_VERSION = "ETGEI-D 0.1 (2026-12-06)"
SOURCE_VERSION = "Ember yearly electricity data, release_generation_yearly_global.csv, downloaded 2026-12-06"
SRC = ["Hydro", "Wind", "Solar", "Nuclear", "Bioenergy", "Other renewables"]
MIN_CAP_GW = 0.01        # below this, capacity factors are not computed
MIN_HIST = {"Hydro": 5, "Wind": 3, "Nuclear": 3, "Solar": 3}
MIN_TWH = 1.0            # micro-system flag
TAU, EPS = 2.0, 0.5      # episode threshold and recovery margin (pp)

VARIANTS = {
    # name: window rule per source  (kind, years)
    "red":      {"Hydro": ("trail", 15), "Wind": ("trail", 5), "Nuclear": ("trail", 5)},
    "centered": {"Hydro": ("center", 15), "Wind": ("center", 5), "Nuclear": ("center", 5)},
    "full":     {"Hydro": ("full", None), "Wind": ("full", None), "Nuclear": ("full", None)},
    "red_solar": {"Hydro": ("trail", 15), "Wind": ("trail", 5), "Nuclear": ("trail", 5),
                  "Solar": ("trail", 5)},
}


# ------------------------------------------------------------------ data
def load():
    d = pd.read_csv(RAW, low_memory=False)
    d = d[d["Area type"] == "Country or economy"]
    keep = SRC + ["Clean", "Total generation", "Fossil"]
    d = d[d["Electricity source"].isin(keep)]
    gen = d.pivot_table(index=["iso3", "Year"] if False else ["ISO 3 code", "Year"],
                        columns="Electricity source", values="Generation (TWh)", aggfunc="sum")
    cap = d.pivot_table(index=["ISO 3 code", "Year"], columns="Electricity source",
                        values="Capacity (GW)", aggfunc="sum")
    gen.columns = ["gen_" + c for c in gen.columns]
    cap.columns = ["cap_" + c for c in cap.columns]
    w = gen.join(cap, how="left").reset_index().rename(columns={"ISO 3 code": "iso3", "Year": "year"})
    meta = d.groupby("ISO 3 code")[["Area", "Continent", "Ember region", "OECD member", "EU member",
                                    "G20 member"]].first().rename_axis("iso3").reset_index()
    w = w.merge(meta, on="iso3", how="left").rename(columns={"Area": "country"})
    w = w.rename(columns={"gen_Clean": "clean", "gen_Total generation": "total", "gen_Fossil": "fossil"})
    for s in SRC:
        w["gen_" + s] = w.get("gen_" + s, np.nan)
        w["cap_" + s] = w.get("cap_" + s, np.nan)
    w = w[(w["year"] >= 2000) & (w["total"] > 0)].sort_values(["iso3", "year"]).reset_index(drop=True)
    return w


# ------------------------------------------------------------------ normalisation
def normalised_gen(df, s, rule):
    """Normalised generation (TWh) for source s in one country (df sorted by year)."""
    kind, n = rule
    Q = df["gen_" + s].to_numpy(float)
    C = df["cap_" + s].to_numpy(float)
    yrs = df["year"].to_numpy()
    valid = (C >= MIN_CAP_GW) & np.isfinite(Q) & (Q >= 0)
    cf = np.where(valid, Q / np.where(C > 0, C, np.nan), np.nan)     # TWh per GW
    cf = np.where(cf > 8.76, np.nan, cf)                              # CF > 100 %: data error
    Cprev = np.r_[np.nan, C[:-1]]
    Cavg = np.where(np.isfinite(Cprev), (C + Cprev) / 2, C)
    out = np.full(len(Q), np.nan)
    for i in range(len(Q)):
        if not valid[i]:
            continue
        if kind == "trail":
            idx = np.where((yrs <= yrs[i]) & (yrs > yrs[i] - n))[0]
        elif kind == "center":
            h = n // 2
            idx = np.where(np.abs(yrs - yrs[i]) <= h)[0]
        else:
            idx = np.arange(len(Q))
        idx = idx[np.isfinite(cf[idx])]
        if len(idx) < MIN_HIST.get(s, 3):
            continue
        if s == "Hydro":                       # RED hydro: mean of yearly ratios x C_N
            out[i] = C[i] * np.mean(cf[idx])
        else:                                  # RED wind: ratio of sums x average capacity
            ca = Cavg[idx]
            out[i] = Cavg[i] * np.nansum(Q[idx]) / np.nansum(ca) if np.nansum(ca) > 0 else np.nan
    return out


def build(w, variant):
    rules = VARIANTS[variant]
    parts = []
    for iso, df in w.groupby("iso3"):
        df = df.copy().reset_index(drop=True)
        ok = np.ones(len(df), bool)
        for s in ["Hydro", "Wind", "Nuclear", "Solar"]:
            g = df["gen_" + s].fillna(0).to_numpy(float)
            if s in rules:
                qn = normalised_gen(df, s, rules[s])
                small = g < 0.01 * df["total"].to_numpy(float)     # source < 1 % of generation
                dev = np.where(np.isfinite(qn), g - qn, np.where(small, 0.0, np.nan))
            else:
                dev = np.zeros(len(df))
            df["dev_" + s] = dev
            ok &= np.isfinite(dev)
        df["norm_ok"] = ok
        parts.append(df)
    v = pd.concat(parts, ignore_index=True)
    E = v["total"]
    v["X"] = 100 * v["clean"] / E
    devW = v["dev_Hydro"] + v["dev_Wind"] + v["dev_Solar"]
    devO = v["dev_Nuclear"]
    dev = devW + devO
    # Displacement assumption: total generation E is held fixed, so the normalised clean output
    # must lie in [0, E]. A shortfall larger than fossil output (dev < clean - E) was met by
    # imports or unserved load, not by displaceable fossil generation -> cap; likewise dev <= clean.
    dev_eff = np.minimum(np.maximum(dev, v["clean"] - E), v["clean"])
    f = np.where(dev != 0, dev_eff / dev.where(dev != 0, 1), 0.0)
    v["cap_binding"] = (np.abs(dev_eff - dev) > 1e-9)
    v["devW"], v["devO"] = devW * f, devO * f
    v["cleanN"] = v["clean"] - v["devW"] - v["devO"]
    v["XN"] = 100 * v["cleanN"] / E
    v["gW"] = 100 * v["devW"] / E           # weather gap in the share (pp)
    v["gO"] = 100 * v["devO"] / E           # nuclear-availability gap (pp)
    return v


# ------------------------------------------------------------------ decomposition
def shapley(c0, e0, c1, e1):
    dc = 50 * ((c1 / e0 - c0 / e0) + (c1 / e1 - c0 / e1))
    de = 50 * ((c0 / e1 - c0 / e0) + (c1 / e1 - c1 / e0))
    return dc, de


def decompose(v):
    """Per country-year drawdown and exact 4-way decomposition on the normalised sample."""
    rows = []
    for iso, df in v.groupby("iso3"):
        df = df[df["norm_ok"]].reset_index(drop=True)
        if len(df) < 5:
            continue
        X = df["X"].to_numpy()
        pk = np.array([int(np.argmax(X[: i + 1])) for i in range(len(X))])
        df["peak_year"] = df["year"].to_numpy()[pk]
        df["M"] = X[pk]
        df["DD"] = df["M"] - df["X"]
        df["DD_pct"] = np.where(df["M"] > 0, 100 * df["DD"] / df["M"], np.nan)
        gW, gO = df["gW"].to_numpy(), df["gO"].to_numpy()
        cN, E = df["cleanN"].to_numpy(), df["total"].to_numpy()
        dc, de = shapley(cN[pk], E[pk], cN, E)
        df["W"] = gW[pk] - gW
        df["O"] = gO[pk] - gO
        df["S"] = -dc
        df["D"] = -de
        df["MN"] = df["XN"].cummax()
        df["DDN"] = df["MN"] - df["XN"]                    # ETGEI-WN
        df["DDN_pct"] = np.where(df["MN"] > 0, 100 * df["DDN"] / df["MN"], np.nan)
        rows.append(df)
    p = pd.concat(rows, ignore_index=True)
    p["check"] = p["DD"] - (p["W"] + p["O"] + p["S"] + p["D"])
    return p


def episodes(p):
    """Drawdown episodes on the raw share (tau, eps), decomposed at the trough."""
    out = []
    for iso, df in p.groupby("iso3"):
        df = df.reset_index(drop=True)
        X = df["X"].to_numpy()
        n, i, peak_i = len(X), 0, 0
        while i < n:
            if X[i] >= X[peak_i]:
                peak_i, i = i, i + 1
                continue
            Mpk, j, tr, rec = X[peak_i], i, i, None
            while j < n:
                if X[j] < X[tr]:
                    tr = j
                if X[j] >= Mpk - EPS:
                    rec = j
                    break
                j += 1
            depth = Mpk - X[tr]
            if depth >= TAU:
                gW, gO = df["gW"].to_numpy(), df["gO"].to_numpy()
                dc, de = shapley(df["cleanN"].iat[peak_i], df["total"].iat[peak_i],
                                 df["cleanN"].iat[tr], df["total"].iat[tr])
                comp = dict(W=gW[peak_i] - gW[tr], O=gO[peak_i] - gO[tr], S=-dc, D=-de)
                out.append(dict(iso3=iso, country=df["country"].iat[0], continent=df["Continent"].iat[0],
                                peak_year=df["year"].iat[peak_i], trough_year=df["year"].iat[tr],
                                rec_year=df["year"].iat[rec] if rec is not None else np.nan,
                                last_year=df["year"].iat[-1], recovered=rec is not None,
                                peak_X=Mpk, trough_X=X[tr], depth_pp=depth,
                                total_TWh_peak=df["total"].iat[peak_i], **comp))
            if rec is None:
                break
            peak_i, i = rec, rec + 1
    e = pd.DataFrame(out)
    e["dur_years"] = np.where(e["recovered"], e["rec_year"], e["last_year"]) - e["peak_year"]
    lab = {"W": "weather/resource", "O": "nuclear availability", "S": "structural loss", "D": "demand dilution"}
    pos = e[["W", "O", "S", "D"]].clip(lower=0)
    share = pos.div(pos.sum(axis=1), axis=0)
    e["dominant"] = share.idxmax(axis=1).map(lab)
    e["dominant_share"] = share.max(axis=1)
    e["type"] = np.where(e["dominant_share"] >= 0.5, e["dominant"], "mixed")
    for c in ["W", "O", "S", "D"]:
        e["share_" + c] = share[c]
    return e


# ------------------------------------------------------------------ validation
DROUGHTS = [  # documented hydro-drought years (literature / grid operators); face-validity check only
    ("BRA", 2001), ("BRA", 2014), ("BRA", 2015), ("BRA", 2021), ("ZMB", 2016), ("ZWE", 2016),
    ("ZMB", 2024), ("ZWE", 2024), ("VNM", 2019), ("VNM", 2023), ("ECU", 2024), ("NOR", 2003),
    ("ESP", 2005), ("ESP", 2012), ("ESP", 2017), ("ESP", 2022), ("PRT", 2005), ("PRT", 2012),
    ("PRT", 2017), ("PRT", 2022), ("ITA", 2022), ("COL", 2016), ("CHN", 2022), ("USA", 2021),
    ("CHL", 2019), ("CHL", 2021), ("KEN", 2009), ("GHA", 2007), ("TUR", 2021), ("FRA", 2022),
]


def validation(p, base):
    rows = []
    for iso, y in DROUGHTS:
        r = p[(p["iso3"] == iso) & (p["year"] == y)]
        if len(r):
            r = r.iloc[0]
            hyd = base[(base["iso3"] == iso) & (base["year"] == y)]
            rows.append(dict(iso3=iso, year=y, country=r["country"], weather_gap_gW=r["gW"],
                             hydro_dev_TWh=hyd["dev_Hydro"].iat[0] if len(hyd) else np.nan,
                             nuclear_gap_gO=r["gO"], X=r["X"], XN=r["XN"]))
    dv = pd.DataFrame(rows)
    # placebo: share of all country-years with negative weather gap
    base_rate = (p["gW"] < 0).mean()
    return dv, base_rate


# ------------------------------------------------------------------ main
def main():
    w = load()
    V = {k: decompose(build(w, k)) for k in VARIANTS}
    p = V["red"].copy()
    base = build(w, "red")
    assert p["check"].abs().max() < 1e-8, "decomposition is not exact"

    # sensitivity band for the weather-normalised drawdown across normalisation rules
    key = ["iso3", "year"]
    band = pd.concat([V[k][key + ["DDN"]].assign(var=k) for k in ["red", "centered", "full"]])
    band = band.pivot_table(index=key, columns="var", values="DDN").reset_index()
    band["DDN_lower"] = band[["red", "centered", "full"]].min(axis=1)
    band["DDN_upper"] = band[["red", "centered", "full"]].max(axis=1)
    p = p.merge(band[key + ["DDN_lower", "DDN_upper"]], on=key, how="left")
    p["micro_flag"] = p.groupby("iso3")["total"].transform("last") < MIN_TWH

    e = episodes(p)
    e = e.merge(p.groupby("iso3")["micro_flag"].last().reset_index(), on="iso3")
    dv, base_rate = validation(p, base)

    # latest-year country table
    last = p.sort_values("year").groupby("iso3").tail(1)
    ctab = last[["iso3", "country", "Continent", "year", "X", "XN", "peak_year", "M", "DD", "DD_pct",
                 "W", "O", "D", "S", "DDN", "DDN_pct", "DDN_lower", "DDN_upper", "total", "micro_flag"]] \
        .rename(columns={"year": "last_year", "M": "peak_X", "total": "total_TWh"}) \
        .sort_values("DD", ascending=False)
    hist = p.groupby("iso3").agg(maxDD=("DD", "max"), maxDDN=("DDN", "max"),
                                 first_year=("year", "min")).reset_index()
    ctab = ctab.merge(hist, on="iso3")
    ctab["temporary"] = ctab["W"] + ctab["O"]
    ctab["persistent"] = ctab["D"] + ctab["S"]
    ctab["nature"] = np.select([ctab["DD"] < TAU, ctab["temporary"] >= ctab["persistent"], ctab["S"] > 0],
                               ["no material drawdown", "mainly temporary", "persistent: structural loss"],
                               "persistent: demand outpacing")

    # aggregate attribution (non-micro, country-years in drawdown >= tau)
    q = p[(~p["micro_flag"]) & (p["DD"] >= TAU)].copy()
    q["temporary"] = q["W"] + q["O"]          # reverts when weather / reactor availability normalise
    q["persistent"] = q["D"] + q["S"]         # = drop in the normalised share
    def _attr(g):
        pos = g[["W", "O", "D", "S"]].clip(lower=0)
        sh = pos.div(pos.sum(axis=1), axis=0).mul(g["DD"], axis=0).sum() / g["DD"].sum()
        return pd.Series({"temporary_share": g["temporary"].sum() / g["DD"].sum(),
                          "persistent_share": g["persistent"].sum() / g["DD"].sum(),
                          "pos_share_W": sh["W"], "pos_share_O": sh["O"], "pos_share_D": sh["D"],
                          "pos_share_S": sh["S"], "country_years": len(g)})
    attr_all = _attr(q)
    attr_cont = q.groupby("Continent").apply(_attr)

    # discriminant / redundancy (non-micro, latest year)
    cl = ctab[~ctab["micro_flag"]]
    disc = cl[["DD", "DDN", "W", "D", "S", "maxDD", "maxDDN"]].corr(method="spearman")
    # rank stability across normalisation rules (latest year, structural drawdown)
    lastv = {k: V[k].sort_values("year").groupby("iso3").tail(1).set_index("iso3")["DDN"] for k in V}
    rs = pd.DataFrame(lastv).corr(method="spearman")
    # how often the raw ranking misleads: top-20 raw DD where structural share < 50 %
    top = cl.head(20).copy()
    top["structural_share"] = top["S"].clip(lower=0) / top[["W", "O", "D", "S"]].clip(lower=0).sum(axis=1)

    # ------------------------------------------------------------ database (long format)
    ind = {"ETGEI": ("DD", "pp"), "ETGEI_pct": ("DD_pct", "% of peak"), "ETGEI_W": ("W", "pp"),
           "ETGEI_O": ("O", "pp"), "ETGEI_D": ("D", "pp"), "ETGEI_S": ("S", "pp"),
           "ETGEI_WN": ("DDN", "pp"), "ETGEI_WN_pct": ("DDN_pct", "% of peak"),
           "clean_share": ("X", "%"), "clean_share_WN": ("XN", "%"),
           "weather_gap": ("gW", "pp"), "nuclear_gap": ("gO", "pp")}
    longs = []
    for k, (col, unit) in ind.items():
        t = p[["iso3", "year", col, "peak_year", "micro_flag"]].rename(columns={col: "estimate"})
        t["indicator_id"] = k
        t["unit"] = unit
        t["lower_ci"] = p["DDN_lower"] if k == "ETGEI_WN" else np.nan
        t["upper_ci"] = p["DDN_upper"] if k == "ETGEI_WN" else np.nan
        t["baseline"] = np.where(k.startswith("ETGEI"), "running peak of raw share since first normalised year",
                                 "none")
        if k.startswith("ETGEI_WN"):
            t["baseline"] = "running peak of normalised share"
        t["window"] = "RED Annex II: hydro 15y trailing, wind & nuclear 5y trailing"
        t["observed_or_estimated"] = np.where(k in ("clean_share",), "observed", "derived")
        t["source_version"] = SOURCE_VERSION
        t["data_coverage"] = "yearly, normalised sample"
        t["quality_flag"] = np.where(t["micro_flag"], "micro_system_<1TWh", "ok")
        t["method_version"] = METHOD_VERSION
        longs.append(t.drop(columns="micro_flag").rename(columns={"year": "date"}))
    db = pd.concat(longs, ignore_index=True)[
        ["iso3", "date", "indicator_id", "estimate", "lower_ci", "upper_ci", "unit", "baseline", "window",
         "observed_or_estimated", "source_version", "data_coverage", "quality_flag", "method_version",
         "peak_year"]]

    panel_cols = ["iso3", "country", "Continent", "Ember region", "OECD member", "EU member", "year",
                  "total", "clean", "cleanN", "X", "XN", "gW", "gO", "dev_Hydro", "dev_Wind", "dev_Nuclear",
                  "peak_year", "M", "DD", "DD_pct", "W", "O", "D", "S", "DDN", "DDN_pct",
                  "DDN_lower", "DDN_upper", "micro_flag"]
    panel = p[panel_cols]
    panel.to_csv(OUT / "etgei_d_panel.csv", index=False)
    db.to_csv(OUT / "etgei_d_database_long.csv", index=False)
    e.to_csv(OUT / "etgei_d_episodes.csv", index=False)
    st = panel.rename(columns={"Ember region": "ember_region", "OECD member": "oecd", "EU member": "eu",
                               "Continent": "continent"}).copy()
    st["oecd"] = st["oecd"].astype(float); st["eu"] = st["eu"].astype(float)
    st["micro_flag"] = st["micro_flag"].astype(float)
    st.to_stata(OUT / "etgei_d_panel.dta", write_index=False, version=118,
                variable_labels={"X": "Clean share of generation (%)", "XN": "Weather/availability-normalised clean share (%)",
                                 "DD": "ETGEI: drawdown from previous peak (pp)", "W": "Drawdown part: weather/resource (pp)",
                                 "O": "Drawdown part: nuclear availability (pp)", "D": "Drawdown part: demand dilution (pp)",
                                 "S": "Drawdown part: structural clean change (pp)", "DDN": "ETGEI-WN: drawdown of normalised share (pp)",
                                 "gW": "Weather gap 100*(dev_Hydro+dev_Wind)/total (pp)", "gO": "Nuclear availability gap 100*dev_Nuclear/total (pp)",
                                 "M": "Running peak of X (pp)", "peak_year": "Year of the running peak",
                                 "DD_pct": "ETGEI relative to peak (% of peak)", "DDN_pct": "ETGEI-WN relative to peak (%)",
                                 "DDN_lower": "ETGEI-WN, minimum across window rules (pp)",
                                 "DDN_upper": "ETGEI-WN, maximum across window rules (pp)",
                                 "total": "Total generation (TWh)", "clean": "Clean generation (TWh)",
                                 "cleanN": "Normalised clean generation (TWh)", "micro_flag": "Total generation < 1 TWh in last year"})

    with pd.ExcelWriter(OUT / "etgei_d_results.xlsx") as xw:
        pd.DataFrame({"field": ["method_version", "source", "formula", "W", "O", "D", "S", "ETGEI_WN",
                                "normalisation", "variants", "episodes", "micro_flag", "sample"],
                      "definition": [METHOD_VERSION, SOURCE_VERSION,
                                     "DD_t = X_p - X_t = W_t + O_t + D_t + S_t (exact)",
                                     "change in weather gap 100*(dev_hydro+dev_wind)/E between peak and t",
                                     "change in nuclear availability gap 100*dev_nuc/E",
                                     "Shapley part of the normalised share due to total generation E",
                                     "Shapley part of the normalised share due to normalised clean generation",
                                     "running-peak drawdown of normalised share X^N",
                                     "RED Annex II: hydro 15y mean CF x C_N; wind avg capacity x 5y pooled CF; nuclear as wind",
                                     "red (baseline), centered, full-sample, red_solar; lower/upper = min/max of red, centered, full",
                                     f"tau={TAU} pp, recovery within {EPS} pp of the peak",
                                     f"total generation < {MIN_TWH} TWh in last year",
                                     "years with normalised data (hydro needs >=5 years of CF history, so most series start 2004)"]}
                     ).to_excel(xw, sheet_name="README", index=False)
        ctab.to_excel(xw, sheet_name="countries_latest", index=False)
        e.to_excel(xw, sheet_name="episodes_typed", index=False)
        e.groupby("type").agg(n=("iso3", "size"), median_depth=("depth_pp", "median"),
                              recovered=("recovered", "mean")).to_excel(xw, sheet_name="typology")
        pd.crosstab(e["continent"], e["type"]).to_excel(xw, sheet_name="typology_by_continent")
        attr_all.rename("value").to_frame().to_excel(xw, sheet_name="attribution_all")
        attr_cont.to_excel(xw, sheet_name="attribution_continent")
        top.to_excel(xw, sheet_name="top20_latest", index=False)
        disc.to_excel(xw, sheet_name="spearman_latest")
        rs.to_excel(xw, sheet_name="rank_stability_variants")
        dv.to_excel(xw, sheet_name="drought_face_validity", index=False)
        panel.to_excel(xw, sheet_name="panel", index=False)

    figs(p, e, ctab, base)

    pd.set_option("display.width", 220, "display.max_columns", 30)
    print("decomposition max error:", p["check"].abs().max())
    print("countries:", p["iso3"].nunique(), "years:", p["year"].min(), "-", p["year"].max(),
          "country-years:", len(p))
    print("\nAttribution of drawdown (all, non-micro, DD>=tau):\n", attr_all.round(3))
    print("\nBy continent:\n", attr_cont.round(2))
    print("\nTypology:\n", e[~e["micro_flag"]]["type"].value_counts())
    print("\nTop-20 latest raw drawdown, components:\n",
          top[["country", "last_year", "peak_year", "X", "DD", "W", "O", "D", "S", "DDN", "structural_share"]]
          .round(2).to_string())
    print("\nSpearman latest:\n", disc.round(2))
    print("\nRank stability:\n", rs.round(2))
    print("\nDrought face validity: share with negative weather gap =", (dv["weather_gap_gW"] < 0).mean().round(2),
          "of", len(dv), "; base rate all country-years =", round(base_rate, 2))
    print(dv.round(2).to_string())


def figs(p, e, ctab, base):
    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
    col = {"W": "#4f81bd", "O": "#9bbb59", "D": "#f79646", "S": "#c0504d"}
    lab = {"W": "Weather / resource", "O": "Nuclear availability", "D": "Demand dilution", "S": "Structural"}

    # 1 current drawdown = temporary (W, O) + persistent (P = D + S); P coloured by its nature
    t = ctab[~ctab["micro_flag"]].head(25).iloc[::-1].copy()
    t["P"] = t["D"] + t["S"]
    y = np.arange(len(t))
    fig, ax = plt.subplots(figsize=(8.5, 7))
    lp = np.zeros(len(t)); ln = np.zeros(len(t))
    pcol = np.where(t["S"] > 0, col["S"], col["D"])
    for c, cl_, lb in [("P", pcol, None), ("W", col["W"], lab["W"]), ("O", col["O"], lab["O"])]:
        v = t[c].to_numpy()
        ax.barh(y, np.where(v > 0, v, 0), left=lp, color=cl_, label=lb); lp += np.where(v > 0, v, 0)
        ax.barh(y, np.where(v < 0, v, 0), left=ln, color=cl_); ln += np.where(v < 0, v, 0)
    ax.barh([], [], color=col["D"], label="Persistent: demand outpaced clean growth (S≤0)")
    ax.barh([], [], color=col["S"], label="Persistent: structural clean loss (S>0)")
    ax.scatter(t["DD"], y, color="k", s=12, zorder=3, label="Total drawdown")
    ax.set_yticks(y, [f"{a} ({int(b)}→{int(c)})" for a, b, c in zip(t["country"], t["peak_year"], t["last_year"])])
    ax.axvline(0, color="k", lw=0.6)
    ax.set_xlabel("Percentage points of clean share below previous peak")
    ax.set_title("ETGEI-D — current drawdown: temporary vs persistent (25 largest, >1 TWh systems)")
    ax.legend(frameon=False, loc="lower right", fontsize=7); fig.tight_layout()
    fig.savefig(FIG / "fig1_current_decomposition.png", dpi=200); plt.close(fig)

    # 2 raw vs normalised share, six cases
    cases = ["BRA", "VNM", "ZMB", "FRA", "BEL", "TWN"]
    fig, axs = plt.subplots(2, 3, figsize=(11, 5.6))
    for ax, iso in zip(axs.flat, cases):
        d = p[p["iso3"] == iso]
        if not len(d):
            continue
        ax.plot(d["year"], d["X"], color="#1f4e79", lw=1.5, label="Clean share (observed)")
        ax.plot(d["year"], d["XN"], color="#c0504d", lw=1.5, ls="--", label="Normalised (RED rule)")
        ax.plot(d["year"], d["M"], color="#999", lw=0.8, ls=":", label="Running peak (observed)")
        ax.set_title(d["country"].iat[0]); ax.set_ylabel("%")
    axs.flat[0].legend(frameon=False, fontsize=7)
    fig.suptitle("Observed vs weather/availability-normalised clean share")
    fig.tight_layout(); fig.savefig(FIG / "fig2_observed_vs_normalised.png", dpi=200); plt.close(fig)

    # 3 typology by continent
    ee = e[~e["micro_flag"]]
    ct = pd.crosstab(ee["continent"], ee["type"], normalize="index")
    order = [c for c in ["structural loss", "demand dilution", "weather/resource", "nuclear availability", "mixed"]
             if c in ct]
    cc = {"structural loss": col["S"], "demand dilution": col["D"], "weather/resource": col["W"],
          "nuclear availability": col["O"], "mixed": "#bbbbbb"}
    fig, ax = plt.subplots(figsize=(7.5, 4))
    left = np.zeros(len(ct))
    for c in order:
        ax.barh(ct.index, ct[c], left=left, color=cc[c], label=c); left += ct[c].to_numpy()
    n = ee["continent"].value_counts()
    ax.set_yticks(range(len(ct)), [f"{i} (n={n.get(i, 0)})" for i in ct.index])
    ax.set_xlabel("Share of drawdown episodes"); ax.set_title("What drives transition setbacks? Episode typology")
    ax.legend(frameon=False, fontsize=7, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.15))
    fig.tight_layout(); fig.savefig(FIG / "fig3_typology_continent.png", dpi=200); plt.close(fig)

    # 4 observed vs weather-normalised drawdown, latest year
    cl = ctab[~ctab["micro_flag"]]
    fig, ax = plt.subplots(figsize=(6, 5))
    ax.scatter(cl["DD"], cl["DDN"], s=14, color="#1f4e79", alpha=0.7)
    m = max(cl["DD"].max(), cl["DDN"].max())
    ax.plot([0, m], [0, m], color="#888", ls=":", lw=0.8)
    for _, r in cl.nlargest(8, "DD").iterrows():
        ax.annotate(r["country"], (r["DD"], r["DDN"]), fontsize=7, xytext=(3, 2), textcoords="offset points")
    ax.set_xlabel("ETGEI (observed share), pp"); ax.set_ylabel("ETGEI-WN (normalised share), pp")
    ax.set_title("Observed vs weather-normalised drawdown, latest year")
    fig.tight_layout(); fig.savefig(FIG / "fig4_observed_vs_normalised_drawdown.png", dpi=200); plt.close(fig)

    # 5 weather gap distribution: drought years vs all
    dv = []
    for iso, y in DROUGHTS:
        r = p[(p["iso3"] == iso) & (p["year"] == y)]
        if len(r):
            dv.append(r["gW"].iat[0])
    fig, ax = plt.subplots(figsize=(6, 4))
    allg = p.loc[~p["micro_flag"], "gW"].clip(-20, 20)
    ax.hist(allg, bins=60, density=True, alpha=0.5, color="#999", label="All country-years")
    ax.hist(np.clip(dv, -20, 20), bins=20, density=True, alpha=0.7, color="#c0504d",
            label=f"Documented drought years (n={len(dv)})")
    ax.axvline(0, color="k", lw=0.6)
    ax.set_xlabel("Weather gap X − X^N (pp; negative = resource shortfall)")
    ax.set_title("Face validity: the weather gap in known hydro-drought years")
    ax.legend(frameon=False); fig.tight_layout()
    fig.savefig(FIG / "fig5_drought_validity.png", dpi=200); plt.close(fig)


if __name__ == "__main__":
    main()
