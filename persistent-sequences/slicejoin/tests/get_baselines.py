"""Fetch five pinned comparison files only when explicitly invoked."""
from pathlib import Path
import hashlib,urllib.request,sys
COMMIT='734ca6d57353663146439e54b2dacb56b54c7079'
ROOT='https://raw.githubusercontent.com/VladimirReshetnikov/ProveIt/'+COMMIT+'/docs/design/catenable-sequences/'
SOURCES={
'direct_sparse_deque/direct_sparse_deque.py':'641c45de0e9cdf47233360be18f97f71dda6951643e7bb35b2be7485579b7759',
'direct_sparse_deque/test_direct_sparse_deque.py':'662ad46408faf3bc33c3822cb48137b4b39c968f585bed82a816cc789987c42d',
'acted_persistent_finger_tree/src/apft.py':'fad8b1a38d50fac5101589d0dcd7526c15bacaae793b0c255aca99e533cf1e23',
'loglog_fusion_deque/loglog_fusion_deque.py':'25f5a8d2fdc8fb7d25eaf458196ec5e84ee659409545a414d99bc04039ab3a96',
'acted_fusion_spine_deque/acted_fusion_spine_deque.py':'1f42a50a6a5c5fa20e1c64e58a553dad718f7dbd411a71ab421f7991eddc027e'}
def verify(path,fetch=False):
    for source,h in SOURCES.items():
        dest=Path(path)/Path(source).name
        if fetch:
            raw=urllib.request.urlopen(ROOT+source,timeout=60).read()
        else:
            raw=dest.read_bytes()
        raw=raw.replace(b'\r\n',b'\n').rstrip()+b'\n'
        if hashlib.sha256(raw).hexdigest()!=h: raise ValueError('Unexpected source: '+source)
        if fetch:
            dest.parent.mkdir(exist_ok=True,parents=True)
            dest.write_bytes(raw)
if __name__=='__main__':
    verify(sys.argv[1] if len(sys.argv)>1 else 'external',True)
