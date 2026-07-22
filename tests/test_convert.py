import importlib.util
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq
from rdflib import Graph, Literal, URIRef
from rdflib.namespace import XSD

ROOT=Path(__file__).parents[1]
SPEC=importlib.util.spec_from_file_location('convert',ROOT/'stages'/'convert.py');C=importlib.util.module_from_spec(SPEC);SPEC.loader.exec_module(C)


def test_classification_semantics_identity_and_exclusions(tmp_path):
 source=tmp_path/'source.parquet';pq.write_table(pa.Table.from_pylist([
  {'smiles':'CCO','label':1},{'smiles':'invalid','label':0},{'smiles':'CCCCCC','label':3}
 ]),source)
 output,coverage=tmp_path/'out.nt',tmp_path/'coverage.json';report=C.convert(source,output,coverage)
 assert report['source_rows']==3 and report['converted_records']==1
 assert report['invalid_smiles']==1 and report['invalid_labels']==1
 assert report['record_count_coverage']==1 and report['identifier_row_coverage']==1
 graph=Graph().parse(output,format='nt')
 ethanol=URIRef(C.HUB+'LFQSCWFLJHTTHZ-UHFFFAOYSA-N')
 assert (None,C.IS_ABOUT,ethanol) in graph
 assert (None,C.HAS_VALUE,Literal(True,datatype=XSD.boolean)) in graph
 assert (None,C.HAS_UNIT,C.UNITLESS) in graph
 assert (None,C.DCTERMS.conformsTo,C.RLLNA_METHOD) in graph
 assert (None,C.PROV_DERIVED,C.PUBLICATION) in graph


def test_complete_source_and_absent_n_hexane(tmp_path):
 source=Path('/mnt/raid2/biobricks/skin-reaction/brick/skin_reaction.parquet')
 if not source.exists(): return
 report=C.convert(source,tmp_path/'full.nt',tmp_path/'coverage.json')
 assert report['source_rows']==report['eligible_rows']==report['converted_records']==404
 assert report['positive_classifications']==274 and report['negative_classifications']==130
 assert report['record_count_coverage']==report['identifier_row_coverage']==report['mapped_cell_coverage']==1
 assert report['n_hexane_source_rows']==1
 graph=Graph().parse(tmp_path/'full.nt',format='nt');nhex=URIRef(C.HUB+'VLKZOEOYAKHREP-UHFFFAOYSA-N')
 assert (nhex,C.SKOS.exactMatch,URIRef('https://identifiers.org/cas/110-54-3')) in graph
 assert (nhex,C.SKOS.exactMatch,URIRef('https://pubchem.ncbi.nlm.nih.gov/compound/8058')) in graph
