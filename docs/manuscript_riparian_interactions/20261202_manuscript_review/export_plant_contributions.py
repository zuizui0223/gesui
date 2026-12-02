"""Export the species terms already summed by the frozen PR 134 plant community model.

Use the PR 134 checkout (5a3a33f), its plant and GBIF source directories and
the archived 451_W_PLANT_NUTRI_GENUS_LABEL_NULL.json from run 44540055631.
"""
import argparse
from hashlib import sha256
import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd


def verify(path, digest, *, text=False):
    data = path.read_bytes()
    if text:
        data = data.replace(b"\r\n", b"\n")
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"Unexpected source contents: {path}")


def export(args):
    source = args.reference / "analysis/20261119_plant_W_genus/plant_W_genus_label_null.py"
    model = args.reference / "analysis/20261115_eu454_plant_nutri/h6_model_if_gate.py"
    verify(source, "f875c21f57fb809a6635be08882dbed396aaaacddc8f9d2381f7fae96a097062", text=True)
    verify(model, "32f0b0b5dc52f835d27898bc10775e7c86044b47ef3ccd85931babc5392ba8d4", text=True)
    verify(args.summary, "1e91925beb033e10066b2c543e99fecd7c1cda22e12ad526cb533e74db325ee8")
    original = json.loads(args.summary.read_bytes())
    spec = importlib.util.spec_from_file_location("plant_genus_pr134", source)
    pr134 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(pr134)
    panel, score, genus, incidence, record, _, _ = pr134.load_immutable_source(args)
    ref, _, _ = pr134.decompose(score, genus)
    taxa_path = pr134.one(args.eiv, "EU454_PLANT_11511_SOURCE_EIV_EXACT_CROSSWALK.csv")
    verify(taxa_path, "ab45f36c0dad047442bb958bcef3135b45014bafec8a70811bcafb6109a02679")
    taxa = pd.read_csv(taxa_path, dtype={"speciesKey": str})
    taxa = taxa.loc[taxa.EIV_NUTRI_exact.notna()].sort_values("speciesKey")
    np.testing.assert_array_equal(taxa.EIV_NUTRI_exact, score)
    np.testing.assert_array_equal(taxa.gbif_canonical_name.str.split().str[0].str.lower(), genus)
    table = pd.DataFrame({
        "species_key": taxa.speciesKey.to_numpy(), "scientific_name": taxa.gbif_canonical_name.to_numpy(),
        "nutrient_score": score, "genus_mean": ref,
        "recorded_basin_periods": (incidence > 0).sum(axis=0),
    })
    for mode, matrix in [("species_equal", incidence), ("record_weight", record)]:
        share_slope = pr134.regression_fwl_weights(panel, matrix)
        within = share_slope * (score - ref)
        target = original["analysis"][mode]["W_beta_decomposition_source_scale"]
        np.testing.assert_allclose([share_slope @ score, share_slope @ ref, within.sum()],
                                   [target["total"], target["between_genus"], target["within_genus"]],
                                   atol=1e-12, rtol=0)
        table[f"{mode}_share_slope"] = share_slope
        table[f"{mode}_within_contribution"] = within
    table.to_csv(args.output, index=False, lineterminator="\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("reference", "eiv", "facets", "summary", "output"):
        parser.add_argument("--" + name, required=True, type=Path)
    export(parser.parse_args())
