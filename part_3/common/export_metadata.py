import argparse
from pathlib import Path
import pandas as pd

def main():
    ap = argparse.ArgumentParser(description="Export SAMPLE_METADATA from the team workbook without modifying it.")
    ap.add_argument("--workbook", required=True)
    ap.add_argument("--sheet", default="SAMPLE_METADATA")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    src, dst = Path(args.workbook), Path(args.out)
    if not src.is_file():
        raise FileNotFoundError(f"Workbook not found: {src}")
    df = pd.read_excel(src, sheet_name=args.sheet, engine="openpyxl")
    if "sample_id" not in df.columns:
        raise ValueError(f"Sheet {args.sheet!r} has no sample_id column. Columns: {list(df.columns)}")
    if df["sample_id"].isna().any() or df["sample_id"].duplicated().any():
        raise ValueError("sample_id contains missing or duplicate values.")
    dst.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(dst, index=False, encoding="utf-8")
    print(f"Exported {len(df)} metadata rows to {dst}")

if __name__ == "__main__":
    main()
