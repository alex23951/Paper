#!/bin/bash
# Fresh rerun of the Zheng paper pipeline from the README steps (5 Dec 2026), then the same pipeline on package 0.4.1.
set -euo pipefail
R=/home/user/rerun1205
SRC=/mnt/project-files/code/analysis/zheng_paper
PKG041=/home/user/alex23951/vt-exit-depth/code/ecg_depth_criteria
READER=/mnt/project-files/notes/A/2026-10-19-qrs-end/calibration/per_beat.csv
mkdir -p $R/dl $R/raw $R/code $R/run_030fix $R/run_041
echo "== $(date -u +%T) step 1: download"
cd $R/dl
if ! echo "27cb0edcb064929a448c13f6bb57a28f  PVCVTRawECGData.zip
6c0e80cea5fcee687e437f3bff35d1c0  Diagnosis.xlsx" | md5sum -c --quiet - 2>/dev/null; then
curl -sS -L -o a1.json https://api.figshare.com/v2/articles/9249308
curl -sS -L -o a2.json https://api.figshare.com/v2/articles/9248786
python3 -I -B - <<'PY'
import json, subprocess
for a in ("a1.json", "a2.json"):
    for f in json.load(open(a))["files"]:
        if f["name"] in ("PVCVTRawECGData.zip", "Diagnosis.xlsx"):
            subprocess.run(["curl", "-sS", "-L", "-o", f["name"], f["download_url"]], check=True)
            print(f["name"], f["size"], f.get("computed_md5"))
PY
fi
md5sum PVCVTRawECGData.zip Diagnosis.xlsx
echo "27cb0edcb064929a448c13f6bb57a28f  PVCVTRawECGData.zip
6c0e80cea5fcee687e437f3bff35d1c0  Diagnosis.xlsx" | md5sum -c -
cd $R/raw && [ -n "$(ls -A $R/raw)" ] || unzip -q -o $R/dl/PVCVTRawECGData.zip
RAW=$(dirname "$(find $R/raw -name '*.csv' | head -1)")
echo "RAW_DIR=$RAW ($(ls $RAW | wc -l) files)"
echo "== $(date -u +%T) copy code"
cp -r $SRC/. $R/code/
mkdir -p $R/code/vendor_041 && cp -r $PKG041/ecg_depth_criteria $R/code/vendor_041/ && find $R/code -name __pycache__ -type d -prune -exec rm -rf {} +
(cd $R/code && find . -type f -name '*.py' -o -name '*.json' -o -name '*.patch' | sort | xargs sha256sum) > $R/code_sha256.txt
cd $R/code
for P in vendor_srsfix vendor_041; do
  if [ $P = vendor_srsfix ]; then O=$R/run_030fix; else O=$R/run_041; fi
  echo "== $(date -u +%T) [$P] step 2-5"
  python3 -I -B xlsx_to_json.py $R/dl/Diagnosis.xlsx $O/diagnosis.json
  python3 -I -B run_vendor.py --pkg $P vendor/score_zheng.py $RAW $O/diagnosis.json $O/rerun --fs 2000 --mv-per-unit 1e-4 > $O/log_u01.txt 2>&1
  python3 -I -B run_vendor.py --pkg $P vendor/score_zheng.py $RAW $O/diagnosis.json $O/rerun_u005 --fs 2000 --mv-per-unit 5e-5 > $O/log_u005.txt 2>&1
  python3 -I -B run_vendor.py --pkg $P vendor/score_zheng.py $RAW $O/diagnosis.json $O/rerun_u02 --fs 2000 --mv-per-unit 2e-4 > $O/log_u02.txt 2>&1
  python3 -I -B capture_inputs.py $RAW $O/rerun/results.json $O/captured > $O/log_capture.txt 2>&1
  python3 -I -B analyse.py $O/rerun/results.json $O/rerun_u005/results.json $O/rerun_u02/results.json $O/captured derivation.json $O/out $P > $O/log_analyse.txt 2>&1
  echo "== $(date -u +%T) [$P] added controls, E6b"
  python3 -I -B added_controls.py $RAW $O/rerun/results.json $O/captured $READER $O/added $P > $O/log_added.txt 2>&1
  python3 -I -B e6b_reader_by_site.py $O/added/E6_reader_marks_per_record.csv $O/added/E6b_reader_marks_by_site.csv > $O/log_e6b.txt 2>&1
  echo "== $(date -u +%T) [$P] figures"
  python3 -B figures_reframed.py $O/out $O/added $O/figs > $O/log_figs.txt 2>&1
  python3 -I -B figures.py $O/rerun/results.json $O/captured $O/out $O/figs_26oct > $O/log_figs26.txt 2>&1
done
echo "== $(date -u +%T) done"
