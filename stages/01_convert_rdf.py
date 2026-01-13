#!/usr/bin/env python3
"""Convert skin-reaction to RDF format."""

from pathlib import Path
from hashlib import md5
from rdflib import Graph, Namespace, Literal
from rdflib.namespace import RDF, XSD
import pandas as pd
import subprocess

BB = Namespace("https://biobricks.ai/ontology/")
SKIN = Namespace("https://biobricks.ai/skin-reaction/")

def smiles_hash(smiles: str) -> str:
    return md5(smiles.encode()).hexdigest()[:16]

def main():
    brick_path = Path("brick")
    brick_path.mkdir(exist_ok=True)

    print("Converting skin-reaction to RDF...")
    subprocess.run(["biobricks", "install", "skin-reaction"], check=True, capture_output=True)

    import biobricks as bb
    assets = bb.assets("skin-reaction")
    df = pd.read_parquet(assets.skin_reaction_parquet)
    print(f"Found {len(df):,} compounds")

    g = Graph()
    g.bind("bb", BB)
    g.bind("skin", SKIN)

    compounds_seen = set()
    for idx, row in df.iterrows():
        smiles = row.get('smiles')
        label = row.get('label')
        if pd.isna(smiles):
            continue

        smiles = str(smiles).strip()
        cmp_hash = smiles_hash(smiles)
        if cmp_hash in compounds_seen:
            continue
        compounds_seen.add(cmp_hash)

        compound_uri = SKIN[f"compound_{cmp_hash}"]
        g.add((compound_uri, RDF.type, BB.ChemicalEntity))
        g.add((compound_uri, BB.smiles, Literal(smiles)))
        if pd.notna(label):
            g.add((compound_uri, BB.skinReactionResult, Literal(int(label), datatype=XSD.integer)))
        g.add((compound_uri, BB.sourceDataset, Literal("Skin Reaction")))

    print(f"Unique compounds: {len(compounds_seen):,}")
    print(f"Total triples: {len(g):,}")

    g.serialize(destination=str(brick_path / "skin-reaction.ttl"), format="turtle")
    g.serialize(destination=str(brick_path / "skin-reaction.nt"), format="nt")

if __name__ == "__main__":
    main()
