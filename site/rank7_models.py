"""Generate Atlas profiles for the five rank-seven models beyond the census."""

import hashlib
import json
from pathlib import Path

CATALOGUE = Path("manuscripts/revised/catalogues/rank7.json")
MANUSCRIPT = Path("manuscripts/revised/rank7-v4.tex")
BLOB = "https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/"
SOURCE = BLOB + "1cc4c72b1ef968c9f54fa93d5f22e9a143135484/"
PINNED_CATALOGUE = "c69f79c8dad269f373b736cdcb9b220c9b773d9ff32365fd344dee4a1806ff0e"
PINNED_MANUSCRIPT = "f82e76877f1eadaaa5c17d51671139da6ed132885393572400658789e9ad59a8"
RANK = 7
CUTOFF = 5
MODELS = {
    "C6plus6": (29, 6, "Near-group category C₆+6", "% @ring C6plus6"),
    "HeckeDual": (30, 10, "Fibonacci Hecke dual on ten simples", r"\label{thm:r23-hecke-dual}"),
    "Rank40": (31, 10, "Morita dual on a five-vertex star", r"\label{thm:r22-forty-realized}"),
    "DihedralPlus12": (32, 12, "Dihedral extension of Rep(D₁₂)", r"\label{thm:r10-dihedral-corank}"),
    "Exceptional": (33, 19, "Fibonacci Hecke dual on two simples", r"\label{thm:r23-hecke-bridge}"),
}
SCOPE = "Outside the published rank-seven census through multiplicity five"


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def compact(value):
    return json.dumps(value, ensure_ascii=False, separators=(",", ":")) + "\n"


def verify_tensor(tensor, multiplicity, ring_id):
    if (len(tensor) != RANK or any(len(matrix) != RANK for matrix in tensor)
            or any(len(row) != RANK for matrix in tensor for row in matrix)):
        raise ValueError(f"Wrong fusion-tensor shape for {ring_id}")
    coefficients = [value for matrix in tensor for row in matrix for value in row]
    if any(type(value) is not int or value < 0 for value in coefficients):
        raise ValueError(f"Invalid fusion coefficient for {ring_id}")
    if max(coefficients) != multiplicity:
        raise ValueError(f"Wrong maximum fusion multiplicity for {ring_id}")


def manuscript_location(lines, marker):
    matches = [index for index, line in enumerate(lines, 1) if marker in line]
    if len(matches) != 1:
        raise ValueError(f"Expected one manuscript construction locator for {marker}")
    return matches[0]


def build(site):
    """Write the standalone model overlay without modifying any census files."""
    from build_cases import additional_invariants, exact_json_integers
    from build_realized import invariants
    from build_ring_properties import derive

    site = Path(site)
    catalogue_raw = (site.parent / CATALOGUE).read_bytes()
    catalogue = json.loads(catalogue_raw)
    manuscript_raw = (site.parent / MANUSCRIPT).read_bytes()
    catalogue_sha = digest(catalogue_raw)
    manuscript_sha = digest(manuscript_raw)
    # A later source revision uses its current line numbers on main.
    catalogue_url = SOURCE if catalogue_sha == PINNED_CATALOGUE else BLOB + "main/"
    manuscript_url = SOURCE if manuscript_sha == PINNED_MANUSCRIPT else BLOB + "main/"
    manuscript_lines = manuscript_raw.decode().splitlines()
    rings = catalogue["rings"]
    if catalogue["rank"] != RANK or catalogue["unit"] != 0 or len(rings) != 33:
        raise ValueError("Unexpected rank-seven catalogue inventory")
    supplemental = [item for item in rings if item["multiplicity"] > CUTOFF]
    if [item["id"] for item in supplemental] != list(MODELS):
        raise ValueError("Unexpected rank-seven models outside the published census")

    records = []
    for item in supplemental:
        ring_id = item["id"]
        number, multiplicity, name, marker = MODELS[ring_id]
        if (item["number"], item["multiplicity"]) != (number, multiplicity):
            raise ValueError(f"Unexpected catalogue row for {ring_id}")
        tensor = item["N"]
        verify_tensor(tensor, multiplicity, ring_id)
        inv = invariants(tensor)  # Includes exact tensor_checks for unit, duality and associativity.
        if inv["dual_indices"] != item["duality"] or inv["commutative"] != item["commutative"]:
            raise ValueError(f"Catalogue invariant disagreement for {ring_id}")
        inv.update(additional_invariants(tensor, inv))
        line = manuscript_location(manuscript_lines, marker)
        model_url = f"{manuscript_url}{MANUSCRIPT.as_posix()}#L{line}"
        # Row 31 has a new proof. Keep its historical profile name and
        # distinguish the spider realization from the star construction.
        proof = "Unitary A₂ spider realization" if ring_id == "Rank40" else name
        citation = {"label": proof, "path": MANUSCRIPT.as_posix(), "url": model_url,
                    "sha256": manuscript_sha, "locator": f"Line {line}"}
        records.append({
            "id": ring_id,
            "atlas_id": None,
            "rank": RANK,
            "multiplicity": multiplicity,
            "name": name,
            "status": "unitarily_realized",
            "existence": "unitary",
            "summary": f"Unitary model in the unrestricted rank-seven classification, row {number}.",
            "basis": [f"X{i}" for i in range(RANK)],
            "unit_index": 0,
            "fusion_tensor": tensor,
            "tensor_sha256": digest(compact(tensor).rstrip("\n").encode()),
            "source_file": CATALOGUE.as_posix(),
            "source_location": f"Catalogue row {number} ({ring_id})",
            "source_url": f"{catalogue_url}{CATALOGUE.as_posix()}",
            "model_reference": f"{proof}, rank-seven classification, row {number}",
            "model_reference_url": model_url,
            "report_url": f"{manuscript_url}{MANUSCRIPT.with_suffix('.pdf').as_posix()}",
            "report_label": "Unrestricted rank-seven classification",
            "evidence": [citation],
            "outside_census": True,
            "census_membership": SCOPE,
            "invariants": exact_json_integers(inv),
            "properties": derive(tensor)["properties"],
            "categorification_scope": {
                "general_status": "realized",
                "level_status": dict.fromkeys(
                    ("general", "pivotal", "spherical", "pseudo_unitary", "unitary"), "realized"),
                "strongest_excluded": None,
                "audit_sources": [citation],
                "model_sources": [citation],
            },
        })

    historical = site / "dist/data/realized_rings.json"
    if historical.is_file():
        published = json.loads(historical.read_bytes())["records"]
        if set(MODELS).intersection(record["id"] for record in published):
            raise ValueError("Rank-seven model identifier collides with the bounded Atlas catalogue")
    target = site / "dist/data/rank7_models.json"
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(compact({"schema": "rank-seven-model-overlay/v1",
                               "catalogue_sha256": catalogue_sha, "records": records}))
    return len(records)


if __name__ == "__main__":
    print(f"Generated {build(Path(__file__).resolve().parent)} rank-seven model profiles")
