# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Exercise package semantic inputs and vault compilation while final geometry is checked."""
import json,sys
import author as a
from semantics import build,regional

if __name__=='__main__':
    mounted=a.HERE/sys.argv[1]/'export'
    source=a.HERE/sys.argv[2]/'export'/(a.SLUG+'.10d')
    cuts=a.HERE/sys.argv[3]/'physical-centroid-replay.json'
    contacts=a.HERE/sys.argv[4]
    paths=[*mounted.glob('components/*.10d'),*mounted.glob('views/*.10d')]
    parts={path.stem:{'member':'outputs/'+path.relative_to(mounted).as_posix(),**a.pin(path)} for path in paths}
    report=json.loads(cuts.read_bytes())['sections']
    witness=json.loads(contacts.read_bytes())['nativeContacts']
    build(a.HERE/'semantic-probe-d',parts,report,a.pin(source),regional(),'registered_dissection','Bilateral geometric joint study.',witness)
