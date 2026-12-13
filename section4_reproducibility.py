#!/usr/bin/env python3
"""
Reproducible analysis for Section 4:
Sensor-Based Assessment of Agrivoltaic Microclimates at Two Contrasting
Agroecological Sites in Ghana.

Input
-----
Compiled_Data (3)(2).xlsx
  Required worksheets: Tamale and Kumasi
  Header row: Excel row 2 (pandas header=1)
  First two columns: date and time
  Data interval: 5 minutes

Outputs
-------
A folder named section4_outputs containing:
  - Table4_site_environment.csv
  - Table5_daily_paired_soil_comparisons.csv
  - Table6_monthly_microclimate_indicators.csv
  - QC_channel_audit.csv
  - paired_daily_differences.csv
  - PNG and PDF figures for soil, canopy and module-temperature summaries
  - Section4_reproducibility_workbook.xlsx

Important
---------
The script applies the physical screening limits stated in the manuscript.
It does not impute or interpolate missing values. All channel-level counts
are exported so that reported QC totals can be reconciled against the paper.
The paired t-tests reproduce the manuscript's daily-pair approach; daily
observations are repeated temporal measurements, not independent plot
replicates. Temporal autocorrelation is not corrected by this script.
"""

import os
from pathlib import Path
import warnings
import matplotlib
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import stats

# ---------------------------------------------------------------------
# 1. USER SETTINGS
# ---------------------------------------------------------------------

BASE_DIR = Path(__file__).resolve().parent
_CANDIDATE_INPUTS = [
    BASE_DIR / "Compiled_Data (3).xlsx",
    BASE_DIR / "03_Generated_Tables" / "Compiled_Data (3).xlsx",
    BASE_DIR / "Compiled_Data (3)(2).xlsx",
]
INPUT_FILE = next((p for p in _CANDIDATE_INPUTS if p.exists()), _CANDIDATE_INPUTS[0])
OUTPUT_DIR = Path(os.environ.get("SECTION4_OUTPUT_DIR", BASE_DIR / "section4_outputs"))

START_DATE = pd.Timestamp("2023-12-10")
END_DATE = pd.Timestamp("2024-02-25")
EXPECTED_INTERVAL_MINUTES = 5
HSF_REFERENCE_C = 35.0
RSM_REFERENCE_EPSILON = 0.5       # Suppress RSM where AG soil moisture <= 0.5%
DAYTIME_IRRADIANCE_THRESHOLD = 20.0  # W m-2; strict greater-than rule

# Physical limits from the manuscript's Section 3.3.
LIMITS = {
    "soil_moisture": (0.1, 100.0),
    "soil_temperature": (5.0, 60.0),
    "canopy_temperature": (5.0, 55.0),
    "canopy_rh": (1.0, 100.0),
    "ambient_temperature": (5.0, 55.0),
    "ambient_rh": (1.0, 100.0),
    "irradiance": (0.0, 1500.0),
    "module_temperature": (5.0, 85.0),
}

SITES = {
    "Tamale": {
        "sheet": "Tamale",
        "site_code": "1",
        "soil_av_prefix": "SH_AV",  # Source workbook uses SH_AV at Tamale
        "soil_ag_prefix": "SM_AG",
        "weather_rh": "WS_RH1",
        "weather_temp": "WS_T1",
        "pv_irradiance": "PI_PV1",
        "pv_module_temp": "PT_PV1",
    },
    "Kumasi": {
        "sheet": "Kumasi",
        "site_code": "2",
        "soil_av_prefix": "SM_AV",
        "soil_ag_prefix": "SM_AG",
        "weather_rh": "WS_RH1",
        "weather_temp": "WS_T1",
        "pv_irradiance": "PI_PV",
        "pv_module_temp": "PT_PV",
    },
}

CROPS = {
    "Tomato": "T",
    "Pepper": "P",
    "Eggplant": "E",
}
MONTHS = ["2023-12", "2024-01", "2024-02"]
MONTH_LABELS = {
    "2023-12": "Dec-23",
    "2024-01": "Jan-24",
    "2024-02": "Feb-24",
}

# ---------------------------------------------------------------------
# 2. GENERAL HELPERS
# ---------------------------------------------------------------------

def numeric(series):
    """Convert sensor entries to numeric; text codes such as E become NaN."""
    return pd.to_numeric(series, errors="coerce")


def read_site(site_name, cfg):
    """Read, timestamp and date-filter one raw five-minute site worksheet."""
    df = pd.read_excel(INPUT_FILE, sheet_name=cfg["sheet"], header=1)

    date_col = df.columns[0]
    time_col = df.columns[1]

    date_text = pd.to_datetime(df[date_col], errors="coerce").dt.strftime("%Y-%m-%d")
    time_text = df[time_col].astype(str).str.strip()
    df["timestamp"] = pd.to_datetime(
        date_text + " " + time_text, errors="coerce"
    )

    df = df.loc[df["timestamp"].notna()].copy()
    df = df.loc[
        (df["timestamp"] >= START_DATE)
        & (df["timestamp"] <= END_DATE + pd.Timedelta(days=1) - pd.Timedelta(minutes=5))
    ].copy()

    df = df.sort_values("timestamp")
    if df["timestamp"].duplicated().any():
        duplicate_count = int(df["timestamp"].duplicated().sum())
        warnings.warn(f"{site_name}: {duplicate_count} duplicate timestamps found.")

    # Derive calendar variables from timestamps, not worksheet row positions.
    df["date"] = df["timestamp"].dt.floor("D")
    df["month"] = df["timestamp"].dt.to_period("M").astype(str)
    df["hour"] = df["timestamp"].dt.hour
    return df


def screened(series, variable):
    """
    Return numeric values after variable-specific physical screening.
    Missing/text values and values outside the inclusive limits become NaN.
    """
    lo, hi = LIMITS[variable]
    x = numeric(series)
    return x.where(x.between(lo, hi, inclusive="both"))


def audit_channel(site, channel, raw, variable):
    """Record raw, numeric, missing/text, out-of-range and valid counts."""
    x = numeric(raw)
    lo, hi = LIMITS[variable]
    numeric_mask = x.notna()
    in_range = x.between(lo, hi, inclusive="both")
    return {
        "Site": site,
        "Channel": channel,
        "Variable": variable,
        "Expected_rows_in_sheet": len(raw),
        "Numeric_rows": int(numeric_mask.sum()),
        "Nonnumeric_or_blank": int((~numeric_mask).sum()),
        "Numeric_out_of_range": int((numeric_mask & ~in_range).sum()),
        "Valid_N": int((numeric_mask & in_range).sum()),
        "Lower_limit": lo,
        "Upper_limit": hi,
    }


def tetens_vpd(temp_c, rh_percent):
    """VPD in kPa using Tetens saturation vapour pressure formulation."""
    es = 0.6108 * np.exp((17.27 * temp_c) / (temp_c + 237.3))
    return es * (1.0 - rh_percent / 100.0)


def monthly_summary(x):
    """Return n, mean, sample SD, minimum, maximum."""
    x = pd.Series(x).dropna()
    if x.empty:
        return {"n": 0, "mean": np.nan, "sd": np.nan,
                "min": np.nan, "max": np.nan}
    return {
        "n": int(x.count()),
        "mean": float(x.mean()),
        "sd": float(x.std(ddof=1)),
        "min": float(x.min()),
        "max": float(x.max()),
    }


def paired_daily_test(daily_wide, site, crop, month, variable, unit):
    """Paired daily AV-AG comparison and two-sided paired t-test."""
    paired = daily_wide[["AV", "AG"]].dropna()
    n = len(paired)
    if n < 2:
        return None, pd.DataFrame()

    delta = paired["AV"] - paired["AG"]
    mean_delta = float(delta.mean())
    sd_delta = float(delta.std(ddof=1))
    se = sd_delta / np.sqrt(n)
    t_stat, p_value = stats.ttest_rel(paired["AV"], paired["AG"], nan_policy="omit")
    critical_t = stats.t.ppf(0.975, df=n - 1)
    ci_low = mean_delta - critical_t * se
    ci_high = mean_delta + critical_t * se

    row = {
        "Site": site,
        "Month": MONTH_LABELS.get(month, month),
        "Crop": crop,
        "Parameter": variable,
        "Unit": unit,
        "Days_N": n,
        "Mean_AV_minus_AG": mean_delta,
        "SE": se,
        "CI95_lower": ci_low,
        "CI95_upper": ci_high,
        "t_statistic": float(t_stat),
        "p_value": float(p_value),
        "Delta_SD": sd_delta,
        "Temporal_dependence_adjusted": "No",
    }
    daily = pd.DataFrame({
        "Site": site, "Month": MONTH_LABELS.get(month, month),
        "Crop": crop, "Parameter": variable,
        "Date": paired.index, "AV_daily_mean": paired["AV"].values,
        "AG_daily_mean": paired["AG"].values,
        "AV_minus_AG": delta.values,
    })
    return row, daily


# ---------------------------------------------------------------------
# 3. READ DATA AND APPLY CHANNEL-LEVEL SCREENING
# ---------------------------------------------------------------------

if not INPUT_FILE.exists():
    raise FileNotFoundError(
        f"Cannot find {INPUT_FILE}. Place the workbook beside this script "
        "or change INPUT_FILE to its full path."
    )

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
site_data = {}
qc_rows = []

for site, cfg in SITES.items():
    raw = read_site(site, cfg)
    d = raw.copy()

    # Weather station channels
    d["WS_T_valid"] = screened(d[cfg["weather_temp"]], "ambient_temperature")
    d["WS_RH_valid"] = screened(d[cfg["weather_rh"]], "ambient_rh")
    d["PI_PV_valid"] = screened(d[cfg["pv_irradiance"]], "irradiance")
    d["PT_PV_valid"] = screened(d[cfg["pv_module_temp"]], "module_temperature")

    for col, var in [
        (cfg["weather_temp"], "ambient_temperature"),
        (cfg["weather_rh"], "ambient_rh"),
        (cfg["pv_irradiance"], "irradiance"),
        (cfg["pv_module_temp"], "module_temperature"),
    ]:
        qc_rows.append(audit_channel(site, col, raw[col], var))

    for crop, code in CROPS.items():
        # Soil channels: AV source header differs between the two site sheets.
        av_sm_col = f'{cfg["soil_av_prefix"]}_{code}{cfg["site_code"]}'
        ag_sm_col = f'{cfg["soil_ag_prefix"]}_{code}{cfg["site_code"]}'
        av_st_col = f"ST_AV_{code}{cfg['site_code']}"
        ag_st_col = f"ST_AG_{code}{cfg['site_code']}"

        # Canopy channels
        av_ah_col = f"AH_AV_{code}{cfg['site_code']}"
        av_at_col = f"AT_AV_{code}{cfg['site_code']}"
        ag_ah_col = f"AH_AG_{code}{cfg['site_code']}"
        ag_at_col = f"AT_AG_{code}{cfg['site_code']}"

        # PV sensors over each AV crop plot
        av_pi_col = f"PI_AV_{code}{cfg['site_code']}"
        av_pt_col = f"PT_AV_{code}{cfg['site_code']}"

        expected = [
            av_sm_col, ag_sm_col, av_st_col, ag_st_col,
            av_ah_col, av_at_col, ag_ah_col, ag_at_col,
            av_pi_col, av_pt_col,
        ]
        missing_columns = [c for c in expected if c not in d.columns]
        if missing_columns:
            raise KeyError(
                f"{site}: expected source columns not found: {missing_columns}. "
                "Check the workbook headers and update the column mapping."
            )

        d[f"SM_AV_{code}"] = screened(d[av_sm_col], "soil_moisture")
        d[f"SM_AG_{code}"] = screened(d[ag_sm_col], "soil_moisture")
        d[f"ST_AV_{code}"] = screened(d[av_st_col], "soil_temperature")
        d[f"ST_AG_{code}"] = screened(d[ag_st_col], "soil_temperature")
        d[f"AT_AV_{code}"] = screened(d[av_at_col], "canopy_temperature")
        d[f"AT_AG_{code}"] = screened(d[ag_at_col], "canopy_temperature")
        d[f"AH_AV_{code}"] = screened(d[av_ah_col], "canopy_rh")
        d[f"AH_AG_{code}"] = screened(d[ag_ah_col], "canopy_rh")
        d[f"PI_AV_{code}"] = screened(d[av_pi_col], "irradiance")
        d[f"PT_AV_{code}"] = screened(d[av_pt_col], "module_temperature")

        for col, var in [
            (av_sm_col, "soil_moisture"), (ag_sm_col, "soil_moisture"),
            (av_st_col, "soil_temperature"), (ag_st_col, "soil_temperature"),
            (av_at_col, "canopy_temperature"), (ag_at_col, "canopy_temperature"),
            (av_ah_col, "canopy_rh"), (ag_ah_col, "canopy_rh"),
            (av_pi_col, "irradiance"), (av_pt_col, "module_temperature"),
        ]:
            qc_rows.append(audit_channel(site, col, raw[col], var))

    site_data[site] = d

qc = pd.DataFrame(qc_rows)
qc.to_csv(OUTPUT_DIR / "QC_channel_audit.csv", index=False)


# ---------------------------------------------------------------------
# 4. SECTION 4.1 — SITE ENVIRONMENT TABLE (MANUSCRIPT TABLE 4)
# ---------------------------------------------------------------------

table4_rows = []

for site, d in site_data.items():
    # Pair ambient temperature and RH on the same valid timestamps, as in a
    # synchronized weather-station summary.
    weather_pair = d[["WS_T_valid", "WS_RH_valid"]].dropna()
    temp = monthly_summary(d["WS_T_valid"])
    rh = monthly_summary(d["WS_RH_valid"])
    irr = monthly_summary(d["PI_PV_valid"])

    table4_rows.extend([
        {
            "Environmental_variable": "Ambient air temperature (°C)",
            "Site": site, "N": temp["n"],
            "Mean": temp["mean"], "SD": temp["sd"],
        },
        {
            "Environmental_variable": "Ambient relative humidity (%)",
            "Site": site, "N": rh["n"],
            "Mean": rh["mean"], "SD": rh["sd"],
        },
        {
            "Environmental_variable": "PV incident irradiance (W m-2)",
            "Site": site, "N": irr["n"],
            "Mean": irr["mean"], "SD": irr["sd"],
        },
    ])

table4 = pd.DataFrame(table4_rows)
table4.to_csv(OUTPUT_DIR / "Table4_site_environment.csv", index=False)


# ---------------------------------------------------------------------
# 5. SECTION 4.2 — DAILY PAIRED SOIL COMPARISONS (MANUSCRIPT TABLE 5)
# ---------------------------------------------------------------------

table5_rows = []
daily_all = []

for site, d in site_data.items():
    for crop, code in CROPS.items():
        for month in MONTHS:
            dm = d.loc[d["month"] == month].copy()
            if dm.empty:
                continue

            for variable, av_col, ag_col, unit in [
                ("Soil moisture", f"SM_AV_{code}", f"SM_AG_{code}", "VWC percentage points"),
                ("Soil temperature", f"ST_AV_{code}", f"ST_AG_{code}", "°C"),
            ]:
                # Daily treatment means; then pair only dates with both treatments.
                daily = dm.groupby("date")[[av_col, ag_col]].mean()
                daily.columns = ["AV", "AG"]
                result, daily_long = paired_daily_test(
                    daily, site, crop, month, variable, unit
                )
                if result is not None:
                    table5_rows.append(result)
                    daily_all.append(daily_long)

table5 = pd.DataFrame(table5_rows)
daily_pairs = pd.concat(daily_all, ignore_index=True) if daily_all else pd.DataFrame()
table5.to_csv(OUTPUT_DIR / "Table5_daily_paired_soil_comparisons.csv", index=False)
daily_pairs.to_csv(OUTPUT_DIR / "paired_daily_differences.csv", index=False)


# ---------------------------------------------------------------------
# 6. SECTION 4.3–4.5 — MONTHLY FEATURE-ENGINEERED INDICATORS (TABLE 6)
# ---------------------------------------------------------------------

table6_rows = []

for site, d in site_data.items():
    cfg = SITES[site]
    for crop, code in CROPS.items():
        for month in MONTHS:
            dm = d.loc[d["month"] == month].copy()
            if dm.empty:
                continue

            row = {
                "Month": MONTH_LABELS[month],
                "Site": site,
                "Crop": crop,
            }

            # 6a. Relative soil moisture difference, calculated at 5-minute
            # synchronized timestamps. AG reference values <= epsilon omitted.
            sm_pair = dm[[f"SM_AV_{code}", f"SM_AG_{code}"]].dropna()
            sm_pair = sm_pair.loc[sm_pair[f"SM_AG_{code}"] > RSM_REFERENCE_EPSILON]
            if len(sm_pair):
                rsm = (
                    (sm_pair[f"SM_AV_{code}"] - sm_pair[f"SM_AG_{code}"])
                    / sm_pair[f"SM_AG_{code}"] * 100.0
                )
                row.update({
                    "RSM_mean_pct": rsm.mean(),
                    "RSM_min_pct": rsm.min(),
                    "RSM_max_pct": rsm.max(),
                    "RSM_valid_N": int(rsm.count()),
                })
            else:
                row.update({
                    "RSM_mean_pct": np.nan, "RSM_min_pct": np.nan,
                    "RSM_max_pct": np.nan, "RSM_valid_N": 0,
                })

            # 6b. Canopy VPD calculated separately for AV and AG.
            for treatment in ["AV", "AG"]:
                at = dm[f"AT_{treatment}_{code}"]
                ah = dm[f"AH_{treatment}_{code}"]
                pair = pd.concat([at, ah], axis=1).dropna()
                if len(pair):
                    vpd = tetens_vpd(pair.iloc[:, 0], pair.iloc[:, 1])
                    row[f"VPD_{treatment}_mean_kPa"] = vpd.mean()
                    row[f"VPD_{treatment}_min_kPa"] = vpd.min()
                    row[f"VPD_{treatment}_max_kPa"] = vpd.max()
                    row[f"VPD_{treatment}_valid_N"] = int(vpd.count())
                else:
                    row[f"VPD_{treatment}_mean_kPa"] = np.nan
                    row[f"VPD_{treatment}_min_kPa"] = np.nan
                    row[f"VPD_{treatment}_max_kPa"] = np.nan
                    row[f"VPD_{treatment}_valid_N"] = 0

            # 6c. HSF: fraction of valid canopy AT observations > 35°C.
            for treatment in ["AV", "AG"]:
                at = dm[f"AT_{treatment}_{code}"].dropna()
                row[f"HSF_{treatment}_pct_gt35C"] = (
                    100.0 * (at > HSF_REFERENCE_C).mean() if len(at) else np.nan
                )
                row[f"HSF_{treatment}_valid_N"] = int(at.count())

            # 6d. RHV: sample SD / arithmetic mean * 100 over each month.
            for treatment in ["AV", "AG"]:
                ah = dm[f"AH_{treatment}_{code}"].dropna()
                row[f"RHV_{treatment}_pct"] = (
                    100.0 * ah.std(ddof=1) / ah.mean()
                    if len(ah) > 1 and ah.mean() != 0 else np.nan
                )
                row[f"RHV_{treatment}_valid_N"] = int(ah.count())

            # 6e. MTR: synchronized PV-only PT minus crop-specific AV PT,
            # only where the PV-only irradiance channel is > 20 W m-2.
            mtr_input = dm[
                ["PT_PV_valid", f"PT_AV_{code}", "PI_PV_valid"]
            ].dropna()
            mtr_input = mtr_input.loc[
                mtr_input["PI_PV_valid"] > DAYTIME_IRRADIANCE_THRESHOLD
            ]
            if len(mtr_input):
                mtr = mtr_input["PT_PV_valid"] - mtr_input[f"PT_AV_{code}"]
                row.update({
                    "MTR_mean_C": mtr.mean(),
                    "MTR_min_C": mtr.min(),
                    "MTR_max_C": mtr.max(),
                    "MTR_valid_N": int(mtr.count()),
                })
            else:
                row.update({
                    "MTR_mean_C": np.nan, "MTR_min_C": np.nan,
                    "MTR_max_C": np.nan, "MTR_valid_N": 0,
                })

            table6_rows.append(row)

table6 = pd.DataFrame(table6_rows)
table6.to_csv(OUTPUT_DIR / "Table6_monthly_microclimate_indicators.csv", index=False)


# ---------------------------------------------------------------------
# 7. FIGURES — CONSISTENT SIMPLE BOX-PLOT STYLE
# ---------------------------------------------------------------------

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.titlesize": 13,
    "axes.titleweight": "bold",
    "axes.labelsize": 10,
    "figure.dpi": 300,
    "savefig.dpi": 300,
})

def save_boxplot_site(site, variable, ylabel, title, filename, ylim=None):
    """Six-category boxplot: Tomato AV/AG, Pepper AV/AG, Eggplant AV/AG."""
    d = site_data[site]
    data, labels = [], []
    for crop, code in CROPS.items():
        for treatment in ["AV", "AG"]:
            col = f"{variable}_{treatment}_{code}"
            vals = d[col].dropna().to_numpy()
            data.append(vals)
            labels.append(f"{crop}\n{treatment}")

    _mpl_ver = tuple(int(p) for p in matplotlib.__version__.split(".")[:2])
    _label_kwarg = {"tick_labels": labels} if _mpl_ver >= (3, 9) else {"labels": labels}

    fig, ax = plt.subplots(figsize=(10.5, 4.8))
    bp = ax.boxplot(
        data, **_label_kwarg, patch_artist=False, showfliers=False,
        medianprops={"color": "#e67e22", "linewidth": 1.6},
        boxprops={"color": "black", "linewidth": 1.2},
        whiskerprops={"color": "black", "linewidth": 1.1},
        capprops={"color": "black", "linewidth": 1.1},
    )
    ax.set_title(title, pad=10)
    ax.set_ylabel(ylabel)
    ax.set_xlabel("")
    ax.grid(False)
    ax.spines["top"].set_visible(True)
    ax.spines["right"].set_visible(True)
    ax.tick_params(axis="x", labelsize=9)
    if ylim:
        ax.set_ylim(*ylim)
    fig.tight_layout()
    fig.savefig(OUTPUT_DIR / f"{filename}.png", bbox_inches="tight")
    fig.savefig(OUTPUT_DIR / f"{filename}.pdf", bbox_inches="tight")
    plt.close(fig)


for site in SITES:
    save_boxplot_site(
        site, "SM", "Soil moisture (%)",
        f"Soil moisture (%) — {site}",
        f"{site}_soil_moisture_boxplot",
    )
    save_boxplot_site(
        site, "ST", "Soil temperature (°C)",
        f"Soil temperature (°C) — {site}",
        f"{site}_soil_temperature_boxplot",
    )
    save_boxplot_site(
        site, "AT", "Canopy air temperature (°C)",
        f"Canopy air temperature (°C) — {site}",
        f"{site}_canopy_air_temperature_boxplot",
    )
    save_boxplot_site(
        site, "AH", "Canopy relative humidity (%)",
        f"Canopy relative humidity (%) — {site}",
        f"{site}_canopy_relative_humidity_boxplot",
        ylim=(0, 105),
    )


# ---------------------------------------------------------------------
# 8. FIGURE 5 — PAIRED DAILY DIFFERENCE FOREST PLOTS
# ---------------------------------------------------------------------

if not table5.empty:
    plot_df = table5.copy()
    plot_df["Label"] = (
        plot_df["Site"] + " | " + plot_df["Month"] + " | " +
        plot_df["Crop"] + " | " + plot_df["Parameter"]
    )

    for parameter, out_name, xlabel in [
        ("Soil moisture", "Figure5_soil_moisture_paired_differences",
         "AV − AG soil moisture difference (VWC percentage points)"),
        ("Soil temperature", "Figure5_soil_temperature_paired_differences",
         "AV − AG soil temperature difference (°C)"),
    ]:
        sub = plot_df.loc[plot_df["Parameter"] == parameter].copy()
        if sub.empty:
            continue
        sub = sub.sort_values(["Site", "Month", "Crop"]).reset_index(drop=True)
        y = np.arange(len(sub))
        x = sub["Mean_AV_minus_AG"].to_numpy()
        lo = sub["CI95_lower"].to_numpy()
        hi = sub["CI95_upper"].to_numpy()

        fig, ax = plt.subplots(figsize=(10.5, max(5.5, 0.32 * len(sub))))
        ax.errorbar(
            x, y, xerr=[x - lo, hi - x], fmt="o",
            color="black", ecolor="gray", capsize=3, markersize=4,
        )
        ax.axvline(0, color="black", linestyle="--", linewidth=1)
        ax.set_yticks(y)
        ax.set_yticklabels(sub["Label"], fontsize=8)
        ax.invert_yaxis()
        ax.set_xlabel(xlabel)
        ax.set_title(f"Daily paired AV–AG differences: {parameter}", weight="bold")
        ax.grid(axis="x", alpha=0.25)
        fig.tight_layout()
        fig.savefig(OUTPUT_DIR / f"{out_name}.png", bbox_inches="tight")
        fig.savefig(OUTPUT_DIR / f"{out_name}.pdf", bbox_inches="tight")
        plt.close(fig)


# ---------------------------------------------------------------------
# 9. EXPORT ALL SECTION 4 TABLES TO ONE EXCEL WORKBOOK
# ---------------------------------------------------------------------

with pd.ExcelWriter(
    OUTPUT_DIR / "Section4_reproducibility_workbook.xlsx",
    engine="openpyxl"
) as writer:
    table4.to_excel(writer, sheet_name="Table4_site_environment", index=False)
    table5.to_excel(writer, sheet_name="Table5_daily_paired", index=False)
    table6.to_excel(writer, sheet_name="Table6_indicators", index=False)
    qc.to_excel(writer, sheet_name="QC_channel_audit", index=False)
    daily_pairs.to_excel(writer, sheet_name="Daily_paired_values", index=False)

print("\nSection 4 processing completed.")
print(f"Input workbook: {INPUT_FILE.resolve()}")
print(f"Output directory: {OUTPUT_DIR.resolve()}")
print(f"Site rows: { {s: len(d) for s, d in site_data.items()} }")
print(f"Table 4 rows: {len(table4)}")
print(f"Table 5 rows: {len(table5)}")
print(f"Table 6 rows: {len(table6)}")
print("\nIMPORTANT: Review QC_channel_audit.csv and reconcile every channel-level")
print("valid count against the manuscript's Table 3 and supplementary QC tables.")
print("Paired t-tests are descriptive temporal comparisons and are not adjusted")
print("for serial autocorrelation or independent plot-level replication.")
