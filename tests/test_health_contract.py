import json
from pathlib import Path
ROOT=Path(__file__).parents[1]
def test_contract():
 assert (ROOT/'.bb/dependencies.txt').read_text().strip()=='skin-reaction'
 assert min(json.loads((ROOT/'health/source-coverage.json').read_text())['thresholds'].values())>=.99
 assert json.loads((ROOT/'health/ontology-policy.json').read_text())['min_score']>=80
