"""Fit with the development pools only. No held-out products are read."""
from experiment import *
from tempfile import TemporaryDirectory

def main(record=False):
    integrity(False)
    fitted={}
    costs={}
    with TemporaryDirectory() as folder:
        engine=Engine(compile_engine(folder))
        costs['mask_build_ns']=engine.setup_ns
        t=now()
        g=grids()
        costs['grid_build_ns']=now()-t
        assert all(g[f'{p},{q}'][2]==direct_rays(p,q)[0] for p,q in PAIRS)
        fitted['grids']=g
        for bits in WIDTHS:
            nums,truth=products(bits,'fit')
            t=now()
            obs=engine.audit(nums)
            audit_time=now()-t
            assert np.all((obs[:,2]==truth)|(obs[:,2]==0))
            t=now()
            f=fit(obs,g)
            costs[str(bits)]=dict(audit_ns=audit_time,all_fits_ns=now()-t)
            f.update(products=fingerprint(nums),obs=fingerprint(obs))
            fitted[str(bits)]=f
            print(bits,f['ratio_beta'],f['exact_beta'],f['training_tests'],f['density_differences'])
    save(HERE/'fitted.json',fitted)
    if record:
        save(HERE/'setup.json',costs)
    print(costs)


if __name__=='__main__':
    main('--record' in sys.argv)
