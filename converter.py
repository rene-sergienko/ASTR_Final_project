"""
Convert a GENEC .v structure file into STELLA-style .hyd and .abn files.

This script does the following:
  1. Reads in the last GENEC structure block
  2. Converts log radius / density / temperature into cgs values
  3. Applies a mass cut
  4. Sorts inner -> outer
  5. Removes duplicate/non-monotonic shells that led to breaks in STELLA (eve)
  6. Thins to a target number of zones
  7. Writes STELLA .hyd and .abn files with correct column order

Usage:
    python3 converter.py P015Z0S0.v0071251 genec_model --mass-cut 1.5

Outputs:
    genec.hyd
    genec.abn
"""

from __future__ import annotations

import argparse
from pathlib import Path
import numpy as np
import pandas as pd

# km dummy dummy dummy H He C N O Ne Na Mg Al Si S Ar Ca FePeak Ni58 Ni56
ABN_ORDER = [
    "H", "He", "C", "N", "O", "Ne", "Na", "Mg", "Al", "Si",
    "S", "Ar", "Ca", "FePeak", "Ni58", "Ni56",
]

# Map GENEC isotope names to STELLA abundances (treats missing columns as zero).
ABN_MAP: dict[str, list[str]] = {
    "H": ["X"],
    "He": ["Y", "Y3"],
    "C": ["C12", "C13", "C14"],
    "N": ["N14", "N15"],
    "O": ["O16", "O17", "O18"],
    "Ne": ["Ne20", "Ne21", "Ne22"],
    "Na": ["Na23"],
    "Mg": ["Mg24", "Mg25", "Mg26"],
    "Al": ["Al26", "Al27"],
    "Si": ["Si28", "Si28alu"],
    "S": ["S32"],
    "Ar": ["Ar36"],
    "Ca": ["Ca40"],
    "FePeak": [
        "Ti44", "Cr48", "Cr56", "Fe52", "Fe53", "Fe54", "Fe55", "Fe56",
        "Co55", "Co56", "Co57",
    ],
    "Ni58": [],
    "Ni56": ["Ni56"],
}


def read_last_genec_block(path: Path) -> tuple[dict[str, str], pd.DataFrame]:
    """Read the final repeated GENEC structure block in a .v file."""
    lines = path.read_text(errors="replace").splitlines()
    headers = [i for i, line in enumerate(lines) if line.lstrip().startswith("#j")]
    if not headers:
        raise ValueError("No '#j' structure header found in GENEC .v file.")

    h = headers[-1]

    meta: dict[str, str] = {}
    if h >= 2 and lines[h - 2].lstrip().startswith("# modnb"):
        keys = lines[h - 2].lstrip("#").split()
        vals = lines[h - 1].split()
        meta = dict(zip(keys, vals))

    cols = lines[h].lstrip("#").split()
    data_rows: list[list[str]] = []

    for line in lines[h + 1:]:
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        vals = line.split()
        if len(vals) >= len(cols):
            data_rows.append(vals[:len(cols)])

    if not data_rows:
        raise ValueError("No numeric rows found after the last '#j' header.")

    df = pd.DataFrame(data_rows, columns=cols).apply(pd.to_numeric, errors="coerce")

    required = ["j", "r", "rho", "t", "Mr"]
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError(f"GENEC file is missing required columns: {missing}")

    df = df.dropna(subset=required).reset_index(drop=True)
    
    return meta, df


def sum_existing(df: pd.DataFrame, names: list[str]) -> np.ndarray:
    out = np.zeros(len(df), dtype=float)
    for name in names:
        if name in df.columns:
            out += df[name].to_numpy(dtype=float)
            
    return out


def normalize_abundances(abn: dict[str, np.ndarray], floor: float = 0.0) -> dict[str, np.ndarray]:
    """Normalize STELLA abundances to sum to 1."""
    for key in abn:
        abn[key] = np.clip(abn[key], floor, None)

    total = np.zeros_like(next(iter(abn.values())))
    for arr in abn.values():
        total += arr

    good = total > 0.0
    for key in abn:
        abn[key][good] /= total[good]

    return abn


def thin_by_index(df: pd.DataFrame, max_zones: int | None) -> pd.DataFrame:
    if max_zones is None or max_zones <= 0 or len(df) <= max_zones:
        return df.reset_index(drop=True)
    idx = np.unique(np.round(np.linspace(0, len(df) - 1, max_zones)).astype(int))
    
    return df.iloc[idx].reset_index(drop=True)


def clean_monotonic_shells(
    df: pd.DataFrame,
    mass_cut: float,
    min_dm: float,
    min_dr_frac: float,
) -> pd.DataFrame:
    """
    Keep only zones with strictly increasing radius and enclosed mass. Before, had to fix a break due to GENEC containing tiny repeated shell points with nearly identical Mr and non-monotonic radius. STELLA interpreted those as negative shell volumes. This removes those points.
    """
    keep: list[int] = []
    last_r = -np.inf
    last_mr = mass_cut

    for i, row in df.iterrows():
        r = float(row["radius_cm"])
        mr = float(row["Mr"])
        dm = mr - last_mr

        radius_ok = r > last_r * (1.0 + min_dr_frac) if np.isfinite(last_r) else True
        mass_ok = dm >= min_dm

        if radius_ok and mass_ok:
            keep.append(i)
            last_r = r
            last_mr = mr

    cleaned = df.loc[keep].reset_index(drop=True)
    if len(cleaned) < 10:
        raise ValueError(
            "Too few zones after monotonic-shell cleaning. Try smaller --min-dm "
            "or inspect the GENEC structure file."
        )
    return cleaned


def convert(
    path: Path,
    outstem: str,
    mass_cut: float,
    max_zones: int | None,
    renormalize: bool,
    min_dm: float,
    min_dr_frac: float,
) -> None:
    meta, df = read_last_genec_block(path)
    df = df.copy()

    df["radius_cm"] = 10.0 ** df["r"]
    df["rho_cgs"] = 10.0 ** df["rho"]
    df["temp_K"] = 10.0 ** df["t"]

    # Sort inner -> outer.
    df = df[df["Mr"] >= mass_cut].sort_values(["Mr", "radius_cm"]).reset_index(drop=True)
    if len(df) < 10:
        raise ValueError("Too few zones after applying mass_cut. Try a smaller --mass-cut.")

    before_clean = len(df)
    df = clean_monotonic_shells(df, mass_cut=mass_cut, min_dm=min_dm, min_dr_frac=min_dr_frac)
    after_clean = len(df)

    # I asked AI for help/tips here. It said to implement something of this sort.
    before_thin = len(df)
    df = thin_by_index(df, max_zones)
    after_thin = len(df)
    df = clean_monotonic_shells(df, mass_cut=mass_cut, min_dm=min_dm, min_dr_frac=min_dr_frac)

    Mr = df["Mr"].to_numpy(float)
    r = df["radius_cm"].to_numpy(float)
    rho = df["rho_cgs"].to_numpy(float)
    temp = df["temp_K"].to_numpy(float)
    nz = len(df)

    # km dMr r rho T u Mr dummy dummy dummy dummy dummy
    dm = np.empty(nz, dtype=float)
    dm[0] = Mr[0] - mass_cut
    dm[1:] = np.diff(Mr)

    if np.any(dm <= 0):
        bad = np.where(dm <= 0)[0][:10] + 1
        raise ValueError(f"Non-positive dMr remains in output zones: {bad}")
    if np.any(np.diff(r) <= 0):
        bad = np.where(np.diff(r) <= 0)[0][:10] + 1
        raise ValueError(f"Non-monotonic radius remains near output zones: {bad}")

    u = np.zeros(nz, dtype=float)

    # Header: timeStart, Nzon, mass_cut, Rcen, rhoCen
    hyd_lines = [f"{0.0:.6E} {nz:5d} {mass_cut:.6E} {r[0]:.6E} {rho[0]:.6E}"]

    for k in range(nz):
        hyd_lines.append(
            f"{k + 1:5d} "
            f"{dm[k]:.16E} {r[k]:.16E} {rho[k]:.16E} {temp[k]:.16E} "
            f"{u[k]:.16E} {Mr[k]:.16E} "
            f"{0.0:.16E} {0.0:.16E} {0.0:.16E} {0.0:.16E} {0.0:.16E}"
        )

    abn = {key: sum_existing(df, names) for key, names in ABN_MAP.items()}
    if renormalize:
        abn = normalize_abundances(abn)

    abn_lines: list[str] = []
    for k in range(nz):
        vals = [abn[name][k] for name in ABN_ORDER]
        abn_lines.append(
            f"{k + 1:5d} {Mr[k]:.6E} {dm[k]:.6E} {r[k]:.6E} "
            + " ".join(f"{v:.6E}" for v in vals)
        )

    Path(f"{outstem}.hyd").write_text("\n".join(hyd_lines) + "\n")
    Path(f"{outstem}.abn").write_text("\n".join(abn_lines) + "\n")

    print(f"Wrote {outstem}.hyd and {outstem}.abn")
    print(f"GENEC metadata: {meta}")
    print(f"Zones after mass cut: {before_clean}")
    print(f"Zones after monotonic cleanup: {after_clean}")
    print(f"Zones after thinning request: {after_thin}")
    print(f"Final zones written: {nz}")
    print(f"Mass range: {Mr[0]:.6f} to {Mr[-1]:.6f} Msun; mass_cut={mass_cut:.6f} Msun")
    print(f"Radius range: {r[0]:.6e} to {r[-1]:.6e} cm")
    print(f"Temperature range: {temp.min():.6e} to {temp.max():.6e} K")
    print(f"Density range: {rho.min():.6e} to {rho.max():.6e} g/cm^3")
    print(f"Min dMr: {dm.min():.6e} Msun")
    print(f"Min positive dr: {np.diff(r).min():.6e} cm")


def main() -> None:
    parser = argparse.ArgumentParser(description="Convert GENEC .v profile to STELLA .hyd & .abn files.")
    parser.add_argument("genec_v_file", type=Path)
    parser.add_argument("outstem")
    parser.add_argument("--mass-cut", type=float, default=1.5, help="Inner mass cut in Msun.")
    parser.add_argument("--max-zones", type=int, default=400, help="Thin to this many zones; use 0 to keep all cleaned zones.")
    parser.add_argument("--min-dm", type=float, default=1e-8, help="Minimum retained shell mass in Msun.")
    parser.add_argument("--min-dr-frac", type=float, default=1e-10, help="Minimum fractional radius increase between retained zones.")
    parser.add_argument("--no-renormalize", action="store_true", help="Do not renormalize grouped abundances to sum to one.")
    args = parser.parse_args()

    convert(
        path=args.genec_v_file,
        outstem=args.outstem,
        mass_cut=args.mass_cut,
        max_zones=None if args.max_zones == 0 else args.max_zones,
        renormalize=not args.no_renormalize,
        min_dm=args.min_dm,
        min_dr_frac=args.min_dr_frac,
    )


if __name__ == "__main__":
    main()
