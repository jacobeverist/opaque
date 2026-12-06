"""Fetch only the pinned reference functions and one recorded NPZ fixture.
No pickled objects or executable repository setup scripts are loaded.
Upstream license is unspecified; preserve attribution and check redistribution rights.
"""
from pathlib import Path
import requests
COMMIT='12e51e1778b6aa0387a200ba4b0f57964aca322e'
BASE=f'https://raw.githubusercontent.com/jacobeverist/opaque/{COMMIT}/'
FILES=['geometry/polygons.py','geometry/pose.py','geometry/pca.py','perception/local_maps.py','perception/posture.py','perception/curves.py']
root=Path(__file__).resolve().parent/'reference'
if __name__=='__main__':
    for part in FILES:
        r=requests.get(BASE+'src/darkmapper/'+part,timeout=60);r.raise_for_status()
        path=root/'darkmapper'/part;path.parent.mkdir(parents=True,exist_ok=True);path.write_bytes(r.content)
    for part in ['darkmapper','darkmapper/geometry','darkmapper/perception']:
        (root/part/'__init__.py').touch()
    r=requests.get(BASE+'tests/fixtures/posture_sequence.npz',timeout=60);r.raise_for_status()
    (root/'posture_sequence.npz').write_bytes(r.content)
    print('Fetched pinned reference source and recorded simulator fixture:',COMMIT)
