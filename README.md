# agrivoltaic-microclimate Across Contrasting Agroecological Zones
Data and analysis for “Sensor-Based Assessment of Agrivoltaic Microclimates Across Contrasting Agroecological Zones in Ghana.”
SECTION 4 REPRODUCIBILITY SCRIPT

Files
- section4_reproducibility.py : complete analysis script
- Compiled_Data (3).xlsx : required source workbook (keep in same folder as the script) access file here: https://docs.google.com/spreadsheets/d/1BfVCdWV3Gk_IpoTIdJii0bLa02sN2Wsz/edit?usp=drive_link&ouid=104732775288508061040&rtpof=true&sd=true 

Install dependencies
    python -m pip install pandas numpy matplotlib scipy openpyxl

Run
    python section4_reproducibility.py

The script reads the Tamale and Kumasi worksheets (Excel header row 2), parses the
five-minute timestamps, applies the variable-specific physical limits documented
in the script, and writes outputs to ./section4_outputs/.

Main outputs
- Table4_site_environment.csv
- Table5_daily_paired_soil_comparisons.csv
- Table6_monthly_microclimate_indicators.csv
- QC_channel_audit.csv
- paired_daily_differences.csv
- Section4_reproducibility_workbook.xlsx
- PNG and PDF figures for soil moisture, soil temperature, canopy air temperature,
  canopy relative humidity, and paired daily AV-AG differences.

Important interpretation notes
1. No missing observations are imputed or interpolated.
2. The 35 C HSF value is treated as an analytical reference threshold.
3. RSM is suppressed where the synchronized AG soil-moisture reference is <= 0.5%.
4. MTR is calculated as PV-only module temperature minus crop-specific AV module
   temperature, for synchronized records with PV-only irradiance > 20 W/m2.
5. Table 5 paired t-tests use daily means and reproduce the manuscript's approach.
   They do not correct for temporal autocorrelation, and daily records are not
   independent experimental plot replicates.
6. Inspect QC_channel_audit.csv and reconcile it with the manuscript's Table 3 and
   supplementary quality-control tables before submission.
7. Check the recomputed Table 6 values against the manuscript. In particular,
   some MTR extrema may differ from the current manuscript table even where means
   are close. Do not overwrite manuscript values until this difference is resolved.

The script uses the source workbook's Tamale soil-moisture AV headers (SH_AV_*)
and Kumasi headers (SM_AV_*), preserving the naming found in the workbook.
