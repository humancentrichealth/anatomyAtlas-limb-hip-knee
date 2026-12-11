# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Preserve the correctly registered superior ligament lane within the labral fit."""
import json
import author as a

def main():
    j=json.loads((a.HERE/'attachment-fits-j.json').read_bytes())
    i=json.loads((a.HERE/'attachment-fits-i.json').read_bytes())
    right='right-acetabular-labrum'
    for station in (6,7,8,9):
        j['profiles'][right][0][station]=i['profiles'][right][0][station]
        j['labralFitting']['right']['rotationFramePreservingShiftsMetres'][station]=0.
    a.save(a.HERE/'attachment-fits-k.json',{'profiles':j['profiles'],'witnesses':j['witnesses'],
        'labralFitting':j['labralFitting'],'localSuperiorIliofemoralRelief':{'side':'right','unchangedStations':[6,7,8,9]},
        'nativePreviousCandidate':a.pin(a.HERE/'attachment-fits-j.json')})

if __name__=='__main__':main()
