"""Check two local projective obstructions against all rank-eleven tight components."""
from pathlib import Path
import json
from rank10_separation_verify import graph_cover,orientation_obstruction
if __name__=='__main__':
    data=json.loads(Path(__file__).with_name('rank11_separation_certificate.json').read_text())
    for item in data['words']:
        orientation_obstruction(11,item)
    words=[tuple(map(tuple,item['word'])) for item in data['words']]
    for component in data['components']:
        assert graph_cover(component,component['anchor'],words,{27:10})==42
