#!/usr/bin/env bash
# Download the MIMIC-IV v3.1 tables used by 01_build_cohort.R.
# MIMIC-IV is credentialed: you need your own PhysioNet account with signed
# data use agreement. Nothing derived from MIMIC-IV is included in this repo.
#
# Usage (from applied/):
#   PHYSIONET_USER=<your username> bash download_mimic.sh
# Prompts once for your PhysioNet password.

set -euo pipefail
: "${PHYSIONET_USER:?set PHYSIONET_USER to your PhysioNet username}"
HOSP="data/raw/hosp"
ICU="data/raw/icu"
BASE="https://physionet.org/files/mimiciv/3.1"
mkdir -p "$HOSP" "$ICU"

read -s -p "PhysioNet password: " PASS
echo

for f in patients.csv.gz admissions.csv.gz diagnoses_icd.csv.gz d_icd_diagnoses.csv.gz; do
  echo "Downloading hosp/$f ..."
  curl -fu "$PHYSIONET_USER:$PASS" -o "$HOSP/$f" "$BASE/hosp/$f"
done

for f in icustays.csv.gz inputevents.csv.gz d_items.csv.gz procedureevents.csv.gz; do
  echo "Downloading icu/$f ..."
  curl -fu "$PHYSIONET_USER:$PASS" -o "$ICU/$f" "$BASE/icu/$f"
done

echo "Done."
