import sys, json, time, warnings
from pathlib import Path
import numpy as np
import openmm as mm
from openmm import app, unit
from pdbfixer import PDBFixer

warnings.filterwarnings("ignore")
D = Path(r"C:\Users\realm\.gemini\antigravity\scratch\Honours_Ferritin_Pipeline\pan_mucorales\conspecific_assemblies")
OUTDIR = Path(r"C:\Users\realm\AppData\Local\Temp\claude\124ea0b85a46b3b2\83d5bd0d-55e6-44cd-b317-a7beb11bf04e\scratchpad")
KIND, SPECIES, THREADS, REPS = sys.argv[1], sys.argv[2].split(","), sys.argv[3], int(sys.argv[4])
COMBOS = {"dimer": ["I_I", "II_II", "I_II"], "3fold": ["I_I_I", "II_II_II", "I_I_II", "I_II_II"]}[KIND]
KCAL = unit.kilocalories_per_mole
ff = app.ForceField("amber14-all.xml", "implicit/obc2.xml")
NB = dict(nonbondedMethod=app.CutoffNonPeriodic, nonbondedCutoff=1.5 * unit.nanometer)
CPU = mm.Platform.getPlatformByName("CPU")
PROP = {"Threads": THREADS}

def sub_context(top, pos, keep):
    mod = app.Modeller(top, pos)
    mod.delete([a for a in top.atoms() if a.residue.chain.index not in keep])
    s = ff.createSystem(mod.topology, constraints=None, **NB)
    return mm.Context(s, mm.VerletIntegrator(0.001), CPU, PROP)

def run(path, tag):
    t0 = time.time()
    fx = PDBFixer(filename=str(path))
    fx.findMissingResidues(); fx.missingResidues = {}
    fx.findNonstandardResidues(); fx.replaceNonstandardResidues()
    fx.findMissingAtoms(); fx.addMissingAtoms(); fx.addMissingHydrogens(7.0)
    top, pos = fx.topology, fx.positions
    P0 = np.array(pos.value_in_unit(unit.nanometer))
    nch = top.getNumChains()
    chain_atoms = [[a.index for a in c.atoms()] for c in top.chains()]
    ca_idx = [a.index for a in top.atoms() if a.name == "CA"]
    system = ff.createSystem(top, constraints=app.HBonds, **NB)
    rest = mm.CustomExternalForce("0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
    rest.addGlobalParameter("k", 1000.0)
    for p in ("x0", "y0", "z0"):
        rest.addPerParticleParameter(p)
    for i in ca_idx:
        rest.addParticle(i, [float(P0[i][0]), float(P0[i][1]), float(P0[i][2])])
    system.addForce(rest)
    sim = app.Simulation(top, system, mm.VerletIntegrator(0.001), CPU, PROP)
    ctx_all = mm.Context(ff.createSystem(top, constraints=None, **NB), mm.VerletIntegrator(0.001), CPU, PROP)
    ctx_ch = [sub_context(top, pos, {i}) for i in range(nch)]
    def e_of(ctx, p):
        ctx.setPositions(p)
        return ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(KCAL)
    def e_int(p):
        pn = [mm.Vec3(*x) for x in p]
        e_all = e_of(ctx_all, pn)
        parts = [e_of(ctx_ch[i], [pn[j] for j in chain_atoms[i]]) for i in range(nch)]
        return e_all - sum(parts), e_all, parts
    reps = []
    rng = np.random.default_rng(12345)
    for r in range(REPS):
        start = P0 + (rng.normal(0.0, 0.02, P0.shape) if r > 0 else 0.0)
        sim.context.setPositions([mm.Vec3(*x) for x in start])
        sim.context.applyConstraints(1e-6)
        sim.minimizeEnergy(tolerance=25.0 * unit.kilojoule_per_mole / unit.nanometer, maxIterations=1000)
        p = sim.context.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        ei, ea, parts = e_int(p)
        reps.append(round(float(ei), 1))
    return {"tag": tag, "n_atoms": top.getNumAtoms(), "dE_int_kcal_reps": reps,
            "dE_int_mean_kcal": round(float(np.mean(reps)), 1), "wall_s": round(time.time() - t0)}

out = OUTDIR / f"mmgbsa_min_{KIND}_{'-'.join(SPECIES)}.jsonl"
for sp in SPECIES:
    for c in COMBOS:
        tag = f"{sp}_{KIND}_{c}"
        try:
            r = run(D / f"{tag}.pdb", tag)
        except Exception as ex:
            r = {"tag": tag, "error": repr(ex)[:300]}
        print(json.dumps(r), flush=True)
        with open(out, "a") as fh:
            fh.write(json.dumps(r) + "\n")
print("DONE", flush=True)
