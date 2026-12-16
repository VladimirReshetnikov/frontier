from tideseq import TideTree, TideSeq, Cap, make_affine_sum_monoid

def example():
    p=make_affine_sum_monoid()
    a=TideTree.from_list(range(128),p,k=0)
    b=TideTree.from_list(range(128,256),p,k=0)
    stream=a.concat(b).with_ends()
    v=stream.push_left(9).apply_all((0,5)).push_left(2).reverse()
    popped,tail=v.pop_left()
    assert popped==5 and tail[-1]==2 and tail[-2]==5
    assert tail.measure_all()==5*256+2
    assert stream.to_list()==list(range(256))
    direct=tail.as_tree()
    assert direct.to_list()==tail.to_list()
    left,right=direct.split_at(140)
    assert right.concat(left).to_list()==tail.to_list()[140:]+tail.to_list()[:140]
    print('Retained total',stream.measure_all(),'edited total',tail.measure_all())
    for profile in [0,1,2,Cap(12)]:
        v=TideSeq.from_list(range(100),p,profile)
        for i in range(250): v=v.push_left(i)
        assert v.query_range(0,250)==sum(range(250))
        assert v[-1]==99
        print('Profile',profile,'length',len(v),'total',v.measure_all())
if __name__=='__main__': example()
