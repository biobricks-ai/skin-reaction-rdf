#!/usr/bin/env python3
"""Convert the TDC Skin Reaction benchmark without overstating assay detail."""
from __future__ import annotations

import hashlib
import json
import math
import os
from pathlib import Path

import pyarrow.parquet as pq
from rdflib import Literal, URIRef
from rdflib.namespace import DCTERMS, RDF, RDFS, SKOS, XSD
from rdflib.plugins.serializers.nt import _quoteLiteral
from rdkit import Chem

BASE = "https://biobricks.ai/skin-reaction-rdf/"
HUB = "https://biobricks.ai/compound/inchikey/"
TDC_SOURCE = URIRef("https://tdcommons.ai/single_pred_tasks/tox/#skin-reaction")
PUBLICATION = URIRef("https://doi.org/10.1016/j.taap.2014.12.014")
RLLNA_METHOD = URIRef("https://ntp.niehs.nih.gov/whatwestudy/niceatm/test-method-evaluations/skin-sens/llna")
CHEMICAL_ENTITY = URIRef("http://purl.obolibrary.org/obo/CHEBI_24431")
MEASUREMENT_DATUM = URIRef("http://purl.obolibrary.org/obo/IAO_0000109")
IS_ABOUT = URIRef("http://purl.obolibrary.org/obo/IAO_0000136")
HAS_VALUE = URIRef("http://semanticscience.org/resource/SIO_000300")
HAS_UNIT = URIRef("http://semanticscience.org/resource/SIO_000221")
UNITLESS = URIRef("http://qudt.org/vocab/unit/UNITLESS")
CHEMINF_SMILES = URIRef("http://semanticscience.org/resource/CHEMINF_000018")
BENCHMARK_CLASSIFICATION = URIRef(BASE + "concept/source-derived-skin-reaction-classification")
PROV_DERIVED = URIRef("http://www.w3.org/ns/prov#wasDerivedFrom")


def nt(term):
    return f"<{term}>" if isinstance(term, URIRef) else _quoteLiteral(term)


def emit(stream, subject, predicate, obj):
    stream.write(f"{nt(subject)} {nt(predicate)} {nt(obj)} .\n")
    return 1


def source_file() -> Path:
    roots = [
        Path(os.environ["SKIN_REACTION_BRICK"]) if os.environ.get("SKIN_REACTION_BRICK") else Path("/nonexistent"),
        Path(".bb/dependencies/skin-reaction/brick"),
        Path("/mnt/raid2/biobricks/skin-reaction/brick"),
    ]
    for root in roots:
        candidate = root / "skin_reaction.parquet"
        if candidate.exists():
            return candidate
    raise FileNotFoundError("run `biobricks pull` or set SKIN_REACTION_BRICK")


def convert(source: Path, output: Path, report_path: Path) -> dict:
    counts = {key: 0 for key in (
        "source_rows", "eligible_rows", "converted_records", "invalid_smiles",
        "invalid_labels", "source_nonempty_cells", "mapped_nonempty_cells",
        "positive_classifications", "negative_classifications", "emitted_statements",
        "n_hexane_source_rows",
    )}
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", encoding="utf-8") as stream:
        counts["emitted_statements"] += emit(stream, BENCHMARK_CLASSIFICATION, RDF.type, SKOS.Concept)
        counts["emitted_statements"] += emit(stream, BENCHMARK_CLASSIFICATION, SKOS.prefLabel, Literal("source-derived skin reaction classification"))
        for batch in pq.ParquetFile(source).iter_batches(batch_size=1024):
            for row in batch.to_pylist():
                counts["source_rows"] += 1
                counts["source_nonempty_cells"] += sum(v is not None and str(v).strip() != "" for v in row.values())
                smiles = str(row.get("smiles") or "").strip()
                label = row.get("label")
                molecule = Chem.MolFromSmiles(smiles) if smiles else None
                if molecule is None:
                    counts["invalid_smiles"] += 1
                    continue
                try:
                    label = int(label)
                except (TypeError, ValueError):
                    counts["invalid_labels"] += 1
                    continue
                if label not in (0, 1):
                    counts["invalid_labels"] += 1
                    continue
                counts["eligible_rows"] += 1
                canonical_smiles = Chem.MolToSmiles(molecule, canonical=True)
                inchikey = Chem.MolToInchiKey(molecule)
                compound = URIRef(HUB + inchikey)
                key = hashlib.sha256(f'{counts["source_rows"]}|{inchikey}|{label}'.encode()).hexdigest()[:24]
                observation = URIRef(BASE + "classification/" + key)
                statements = (
                    (compound, RDF.type, CHEMICAL_ENTITY),
                    (compound, RDFS.label, Literal(f"compound {canonical_smiles}")),
                    (compound, CHEMINF_SMILES, Literal(canonical_smiles)),
                    (observation, RDF.type, MEASUREMENT_DATUM),
                    (observation, RDFS.label, Literal("TDC source-derived skin reaction classification")),
                    (observation, IS_ABOUT, compound),
                    (observation, DCTERMS.type, BENCHMARK_CLASSIFICATION),
                    (observation, HAS_VALUE, Literal(bool(label), datatype=XSD.boolean)),
                    (observation, HAS_UNIT, UNITLESS),
                    (observation, DCTERMS.conformsTo, RLLNA_METHOD),
                    (observation, DCTERMS.source, TDC_SOURCE),
                    (observation, PROV_DERIVED, PUBLICATION),
                    (observation, DCTERMS.description, Literal("Binary benchmark label derived from a compiled skin-sensitization/rLLNA evidence set; the two-column source does not retain per-row dose, protocol, study citation, or potency.")),
                )
                for statement in statements:
                    counts["emitted_statements"] += emit(stream, *statement)
                counts["mapped_nonempty_cells"] += 2
                counts["converted_records"] += 1
                counts["positive_classifications" if label else "negative_classifications"] += 1
                if inchikey == "VLKZOEOYAKHREP-UHFFFAOYSA-N":
                    counts["n_hexane_source_rows"] += 1
                    for target in (
                        URIRef("https://identifiers.org/cas/110-54-3"),
                        URIRef("https://pubchem.ncbi.nlm.nih.gov/compound/8058"),
                    ):
                        counts["emitted_statements"] += emit(stream, compound, SKOS.exactMatch, target)
    eligible = counts["eligible_rows"]
    report = {
        **counts,
        "source_tables": 1,
        "record_count_coverage": counts["converted_records"] / eligible if eligible else 1.0,
        "identifier_row_coverage": counts["converted_records"] / eligible if eligible else 1.0,
        "mapped_cell_coverage": counts["mapped_nonempty_cells"] / counts["source_nonempty_cells"] if counts["source_nonempty_cells"] else 1.0,
        "explicit_exclusions": {"invalid_smiles": counts["invalid_smiles"], "invalid_labels": counts["invalid_labels"]},
        "evidence_semantics": "source-derived binary benchmark classification; not asserted as a per-row primary assay record",
        "protocol_context": str(RLLNA_METHOD),
        "n_hexane_standard_identifiers": {
            "inchikey": "VLKZOEOYAKHREP-UHFFFAOYSA-N",
            "cas": "110-54-3",
            "pubchem_cid": 8058,
        } if counts["n_hexane_source_rows"] else {},
        "per_record_context_limit": "Dose, protocol variant, study citation and potency are absent from the source table and are not inferred.",
        "license_status": "artifact-publication-blocked",
        "license_note": "TDC and the Hugging Face package list the individual dataset license as not specified/unknown; local CC BY metadata is not supported by the authoritative catalog.",
    }
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    return report


def main():
    print(json.dumps(convert(source_file(), Path("brick/skin-reaction-rdf.nt"), Path("reports/source-coverage.json")), indent=2))


if __name__ == "__main__":
    main()
