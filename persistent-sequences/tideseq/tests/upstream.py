"""Re-execute DSD checks with an output-only adapter for an absent diagnostic."""
from adapters import ds, TideTree, TideSeq
import test_direct_sparse_deque as tests
from contextlib import redirect_stdout
import io
if __name__=='__main__':
    if not __debug__: raise RuntimeError('enable assertions')
    for cls in (ds.DirectSparseDeque,TideTree,TideSeq):
        tests.DirectSparseDeque=cls
        if cls is not ds.DirectSparseDeque:
            cls.chunk_count=lambda self: 'n/a'
        try:
            with redirect_stdout(io.StringIO()):
                tests.test_dsd_full_fuzz()
                tests.test_dsd_large_scale_and_cdfr()
            print(cls.__name__,'passed both upstream checks')
        finally:
            if cls is not ds.DirectSparseDeque: del cls.chunk_count
