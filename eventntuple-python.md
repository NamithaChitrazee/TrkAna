# Skill: Working with the Mu2e EventNtuple via uproot + awkward

## When to use this skill
Use this skill whenever a user asks you to read, analyse, plot, cut on, or
otherwise manipulate a Mu2e `EventNtuple` ROOT file (the TTree named
`ntuple` produced by the `EventNtupleMaker` art module). It tells you
(a) exactly what branches exist and how they nest, (b) how to avoid
inventing branches that do not exist, and (c) how to build correctly
broadcast boolean masks across branches that may live at different
"levels" of jaggedness.

---

## 1. Structure of the ntuple

The file contains a single TTree, `ntuple`, plus a small `version`
TH1I (major / minor / patch). Every branch is one of four
**dimensional levels**, and operations across levels require explicit
broadcasting (see Section 3).

### 1.1 Dimensional levels

Let `N_evt` = number of events. For each event we have:

| Level | Shape per event | Examples |
|------:|-----------------|----------|
| **L0 — scalar/event** | one value | `evtinfo.event`, `evtinfo.run`, `hitcount.nsd`, `crvsummary.totalPEs` |
| **L0a — fixed array** | fixed length C array | `trig_<path>` (one bool per trig path), `evtwt._weights[50]`, `<branch>qual._qualsAndCalibs[50]` |
| **L1 — per-track (or per-cluster, per-hit-coincidence...)** | `var` length | `de.status`, `de.nactive`, `caloclusters.energyDep_`, `crvcoincs.PEs` |
| **L2 — per-track × per-segment (or per-track × per-hit)** | `var * var` | `desegs.time`, `desegpars_lh.rad`, `dehits.edep`, `dehitsmc.pdg` |
| **L3 — inside an L2 record (rare)** | `var * var * var` | `dehits.etime` (TDCTimes — fixed length 2 inside the L2 hit) |

The track-collection prefix (`de`, `ue`, `dm`, ...) is configurable
in fhicl via the `branches` sequence. **You must inspect the file**
with `tree.keys()` to confirm which prefixes are present; do not
assume `de` exists. Below, `<b>` stands for any configured branch
prefix.

### 1.2 Event-level (L0) branches

```
evtinfo.{event, run, subrun, nprotons, pbtime, pbterr}             # int/int/int/int/float/float
evtinfomc.{nprotons, pbtime}                                       # int/float       (only if FillMCInfo)
hitcount.{nsd, nesel, nrsel, ntsel, nbkg}                          # int
tcnt.n<b>           per configured branch <b>                      # int
crvsummary.{totalPEs, nHitCounters}                                # int          (only if FillCRVCoincs)
crvsummarymc.{totalEnergyDeposited, minPathLayer, maxPathLayer,
              nHitCounters, pos.fCoordinates.{fX,fY,fZ},
              sectorNumber, sectorType, pdgId}                     # (only if MC + CRV)
```

### 1.3 Fixed-array (L0a) branches

Lengths are baked into the C++ struct at compile time:

```
evtwt._weights                     float[50]   (n_weights gives valid count)
<b>qual._qualsAndCalibs            float[50]   interleaved (value, calib) pairs
<b>qual<k>._qualsAndCalibs         float[50]   for k=2,3,...
<b>pid._qualsAndCalibs             float[50]
trig_<pathname>                    bool        scalar per path (one branch per HLT path)
tcnt._counts                       int[50]     per-collection track counts
```

### 1.4 Per-track (L1) branches — one entry per KalSeed in the event

For each configured branch prefix `<b>`:

```
<b>.{status, goodfit, seedalg, fitalg, pdg,
     nhits, ndof, nactive, ndouble, ndactive,
     nplanes, npanels, planespan,
     nnullambig, nmat, nmatactive,
     nesel, nrsel, ntsel, nbkg, nsel, nseg,
     nipaup, nipadown, nstup, nstdown,
     tsdainter, opainter, firststinter,
     chisq, fitcon, radlen,
     firsthit, lasthit, maxgap, avggap, avgedep}

<b>calohit.{active, did, poca.fCoordinates.{fX,fY,fZ},
            mom.fCoordinates.{fX,fY,fZ},
            cdepth, trkdepth, dphidot, doca, dt,
            ptoca, tocavar,
            tresid, tresidmvar, tresidpvar,
            ctime, ctimeerr, csize, edep, edeperr}

<b>mc.{...TrkInfoMC fields...}                       (only if MC + branch.fillMC)
<b>calohitmc.{nsim, etot, tavg, eprimary, tprimary,
              simParticleIds[], simRels[], prel}     (jagged inner vectors)
```

All `<b>*` L1 branches have **identical outer length** within a single
event: the number of `KalSeed` pointers in `tcnt.n<b>`. They are
*not* aligned with `<b'>*` for a different prefix.

### 1.5 Per-track-per-segment / per-track-per-hit (L2) branches

These are nested vectors `var * var * <record>`:

```
<b>segs.{mom.fCoordinates.{fX,fY,fZ},
         pos.fCoordinates.{fX,fY,fZ},
         time, dmom, momerr, inbounds, gap, sid, sindex}

<b>segpars_lh.{rad, lam, cx, cy, phi0, t0,
                raderr, lamerr, cxerr, cyerr, phi0err, t0err,
                maxr (DEPRECATED), d0 (DEPRECATED), tanDip (DEPRECATED)}
                                                  # only if FitType == LoopHelix
<b>segpars_ch.{d0, phi0, omega, z0, tanDip, t0,
                d0err, phi0err, omegaerr, z0err, tanDiperr, t0err,
                maxr (DEPRECATED)}                # only if FitType == CentralHelix
<b>segpars_kl.{d0, phi0, z0, theta, mom, t0,
                d0err, phi0err, z0err, thetaerr, momerr, t0err}
                                                  # only if FitType == KinematicLine

<b>mcvd.{...MCStepInfo fields...}                 # MC steps at virtual detectors

<b>hits.{plane, panel, layer, straw, state, algo,
         frozen, usetot, usedriftdt, useabsdt, usendvar,
         bkgqual, signqual, driftqual, chi2qual,
         earlyend, edep, wdist, werr, tottdrift,
         etime[2], tot[2],                        # L3: fixed length 2
         ptoca, stoca,
         rdoca, rdocavar, rdt, rtocavar,
         udoca, udocavar, udt, utocavar,
         rupos, uupos, rdrift, cdrift,
         sderr, uderr, dvel, lang,
         utresid, utresidmvar, utresidpvar,
         udresid, udresidmvar, udresidpvar,
         ulresid, ulresidmvar, ulresidpvar,
         rtresid, rtresidmvar, rtresidpvar,
         rdresid, rdresidmvar, rdresidpvar,
         rlresid, rlresidmvar, rlresidpvar,
         wdot, poca.fCoordinates.{fX,fY,fZ},
         uwirephi, ustrawdist, ustrawphi, dhit, dactive}
                          # only if FillHitInfo (or diagLevel>1)
<b>hitcalibs.{...TrkStrawHitCalibInfo fields...}  # only if FillHitCalibInfo
<b>mats.{...TrkStrawMatInfo fields...}            # only if FillHitInfo
<b>hitsmc.{pdg, gen, startCode, ambig, earlyend,
            rel, t0, tdrift, rdrift, tprop,
            dist, doca, len, edep, mom,
            twdot, tau, cdist, phi, lang,
            strawdoca, strawphi,
            cpos.fCoordinates.{fX,fY,fZ}, recohit}   # only if MC + FillHitInfo

<b>mcsim.{valid, id, nhits, nactive, rank,
          pdg, startCode, stopCode, gen, time, index,
          mom.{...}, pos.{...}, endmom.{...}, endpos.{...},
          prirel, trkrel}
<b>segsmc.{...SurfaceStepInfo fields...}             # only if SurfaceStepCollectionTag
<b>mcsic_<inst>.{...MCStepInfos fields...}           # extra MCStep collections
<b>mcssi_<inst>.{...MCStepSummaryInfo fields...}
```

**Alignment rule for L2:** the *outer* axis matches `<b>` L1 branches
(one entry per track). The *inner* axis differs per L2 family:
`<b>segs`, `<b>segpars_*`, `<b>mcvd`, `<b>segsmc` are indexed by
**segment**; `<b>hits`, `<b>hitcalibs`, `<b>hitsmc` are indexed by
**straw hit**; `<b>mats` by **material crossing**; `<b>mcsim` by
**rank** in the genealogy. **Do not assume the inner dimension of two
different L2 families are equal.**

### 1.6 Calorimeter (event-level lists, with internal index links)

```
caloclusters.{diskID_, time_, timeErr_, energyDep_, energyDepErr_,
              cog_.fCoordinates.{fX,fY,fZ}, hits_[], size_, isSplit_}
calohits.{crystalId_, nSiPMs_, time_, timeErr_, eDep_, eDepErr_,
          recoDigis_[], clusterIdx_, crystalPos_.fCoordinates.{fX,fY,fZ}}
calorecodigis.{...}            # only if FillCaloRecoDigis
calodigis.{...}                # only if FillCaloDigis
caloclustersmc.{...CaloClusterInfoMC fields...}
calomcsim.{...SimInfo fields...}
```

These are L1 lists at event level with **integer cross-references**:
`caloclusters.hits_` is `var * var * int` indexing into the
`calohits` list of the *same event*; `calohits.recoDigis_` indexes
`calorecodigis`; `calorecodigis.caloDigiIdx_` indexes `calodigis`;
`calohits.clusterIdx_` is the reverse pointer. Use `ak` indexing to
follow the references; *never* assume positional alignment between
`caloclusters` and `calohits`.

### 1.7 CRV (event-level lists)

```
crvcoincs.{sectorType, pos.fCoordinates.{fX,fY,fZ},
           timeStart, timeEnd, time, PEs,
           PEsPerLayer[nLayers], sidePEsPerLayer[nLayers*2],
           nHits, nLayers, angle}
crvcoincsmc.{valid, pdgId, primaryPdgId, primaryE,
             primary.{...}, parentPdgId, parentE, parent.{...},
             gparentPdgId, gparentE, gparent.{...},
             pos.{...}, time, depositedEnergy}
crvcoincsmcplane.{...CrvPlaneInfoMC fields...}
crvpulses.{...}            # only if FillCRVPulses
crvpulsesmc.{...}
crvdigis.{...}             # only if FillCRVDigis
```

`crvcoincs[i]` is aligned with `crvcoincsmc[i]` and
`crvcoincsmcplane[i]` (same outer length, parallel ordering).
There is also a per-track best-CRV link `<b>bestcrv.*` /
`<b>bestcrvmc.*` produced by `BestCrvHitDeltaT_module` — check for
its presence with `tree.keys()` before using it.

### 1.8 Misc event-level lists

```
timeclusters.{nhits, nStrawHits, t0, ecalo, tcalo,
              pos.fCoordinates.{fX,fY,fZ}}              # only if FillTimeClusterInfo
helices.{nch, ncha, nsh, nsha, flag, t0err, mom,
         chi2xy, chi2fz, ecalo}                        # only if FillHelixInfo
mcsteps_<inst>.{...MCStepInfos fields...}              # only if MC + StepPointMCTags
```

### 1.9 Quick reference for the four shapes you will encounter

```
event scalar         arr.shape == (N_evt,)
event jagged (L1)    type: N_evt * var * record           ak.num(arr, axis=1)
track jagged (L2)    type: N_evt * var * var * record     ak.num(arr, axis=2)
inside L2 (L3)       type: ... * var * var * <fixed>      e.g. etime, tot
```

---

## 1bis. How to actually access branches with uproot

> **Branch names listed in Sections 1.2–1.8 are *logical* paths. They are
> not all directly accessible as strings to `tree[...]` or
> `tree.arrays([...])`.** Whether dotted-string access works depends on
> whether ROOT *split* the branch into sub-branches when writing the
> file. You must check `tree.keys()` and use the right pattern.

### 1bis.1 The two storage layouts

For each top-level branch `X` produced by `EventNtupleMaker`, one of:

* **Split** — `tree.keys()` contains both `'X'` and one or more
  `'X/<sub>'` entries (e.g. `'trk'`, `'trk/trk.nactive'`,
  `'trk/trk.chisq'`, ... or `'evtinfo'`, `'evtinfo/run'`,
  `'evtinfo/event'`, ...). Each `<sub>` is a real TLeaf and can be
  read individually.
* **Unsplit** — `tree.keys()` contains only `'X'` (no `'X/...'`
  children). The branch is serialised as one blob and uproot returns
  it as a single record/array. You **cannot** name a subfield as a
  string; you must read the whole branch and drill in with awkward
  attribute access.

In `foo.root` (prefix `trk`) the split / unsplit partition is:

```
SPLIT  : evtinfo, evtinfomc, hitcount, crvsummary, crvsummarymc,
         caloclusters, caloclustersmc, calohits, calohitsmc,
         calodigisim, calomcsim, crvcoincs, crvcoincsmc, crvcoincsmcplane,
         trk, trkcalohit, trkcalohitmc, trkmc, trkpid, trkqual

UNSPLIT: evtwt., tcnt.<...>, trig_<path>,
         trksegs, trksegpars_lh, trkhits, trkhitsmc, trkmats,
         trkmcsim, trkmcvd, trksegsmc
```

The split / unsplit choice is set by the producer code, **not** by
fhicl, and may differ in your file. Always re-derive from
`tree.keys()` (Section 1bis.4).

### 1bis.2 Access rules — split branches

Split branches encode the parent prefix into the subbranch's
**string name**, but with two stylistic conventions you must
recognise:

1. **Most split branches** — sub-name is `parent.field`
   (e.g. `'trk/trk.nactive'`, `'trkcalohit/trkcalohit.active'`,
   `'caloclusters/caloclusters.energyDep_'`). Both forms work
   for *lookup* (`tree[...]` / `tree.arrays([...])`), because
   uproot's resolver matches on the leaf basename:

   ```python
   tree['trk.nactive'].array()         # OK (uproot resolves 'trk.nactive')
   tree['trk/trk.nactive'].array()     # OK (full path)
   tree.arrays(['trk.nactive'])        # OK
   tree['trk'].array().fields          # ['trk.status', 'trk.goodfit', ...]
   tree['trk'].array()['trk.nactive']  # OK (note: field name keeps the prefix!)
   ```

   **But for *membership* tests (`name in tree.keys()` /
   `name in tree`) only the full directory-prefixed form is
   listed.** See Section 1bis.6.

2. **`evtinfo` / `evtinfomc` / `hitcount`** — sub-name is the bare
   field, **no parent prefix**:
   `'evtinfo/run'`, `'evtinfo/event'`, `'hitcount/nsd'`, ... Therefore
   `tree['evtinfo.run']` **fails** and `tree.arrays(['evtinfo.run'])`
   **fails**. Use one of:

   ```python
   tree['evtinfo/run'].array()         # OK (full path)
   tree['evtinfo'].array().run         # OK (whole-record then attribute)
   tree.arrays(['evtinfo/run'])        # OK
   tree.arrays(['evtinfo'])            # OK; gives a record with .run, .event, ...
   ```

3. **Nested split** (e.g. `crvsummarymc/pos`, which itself contains
   `pos.fCoordinates.fX`) — use `/` between split levels and `.`
   only within an unsplit blob:

   ```python
   tree['crvsummarymc/pos/pos.fCoordinates.fX'].array()   # OK
   tree['crvsummarymc/pos'].array()['pos.fCoordinates.fX'] # OK
   tree['crvsummarymc.pos.fCoordinates.fX']               # FAILS
   ```

### 1bis.3 Access rules — unsplit branches

For every branch in the UNSPLIT list, the **only** correct pattern is:

```python
arr = tree['X'].array()        # or .arrays(['X'])['X']
arr.<field>                    # awkward attribute access
arr.<field>.<subfield>         # for nested records (e.g. .mom.fCoordinates.fX)
```

Concretely, for the per-track-per-segment branches and friends:

```python
# WRONG — these will raise KeyInFileError
tree['trksegs.sid'].array()
tree['trksegs.mom.fCoordinates.fX'].array()
tree.arrays(['trksegs.sid', 'trksegpars_lh.rad'])

# RIGHT
segs   = tree['trksegs'].array()
sid    = segs.sid                                  # var * var * int32
px     = segs.mom.fCoordinates.fX                  # var * var * float32
py     = segs.mom.fCoordinates.fY
pz     = segs.mom.fCoordinates.fZ
pmag   = (px**2 + py**2 + pz**2) ** 0.5

lh     = tree['trksegpars_lh'].array()
rad    = lh.rad                                    # var * var * float32
lam    = lh.lam

mcsim  = tree['trkmcsim'].array()
mc_pdg = mcsim.pdg                                 # var * var * int32
mc_p   = (mcsim.mom.fCoordinates.fX**2
        + mcsim.mom.fCoordinates.fY**2
        + mcsim.mom.fCoordinates.fZ**2) ** 0.5
```

Special unsplit names with punctuation:

```python
tree['evtwt.'].array()                  # note trailing dot in the key
tree['tcnt.ntrk'].array()               # tcnt children are individual unsplit leaves
tree['trig_apr_TrkDe_80m70p'].array()   # one branch per trigger path
```

Reading multiple unsplit branches at once is fine — just use the
*whole-branch* names:

```python
data = tree.arrays([
    'trksegs', 'trksegpars_lh', 'trkmcsim',
    'trk',                # whole split-record at once is also OK
    'evtinfo/run', 'evtinfo/event',
    'crvsummary/totalPEs',
])
sid  = data['trksegs'].sid
nact = data['trk']['trk.nactive']     # field name keeps the 'trk.' prefix
run  = data['evtinfo/run']
totPE = data['crvsummary/totalPEs']
```

### 1bis.4 Always derive the split/unsplit map for *your* file

```python
import uproot
tree = uproot.open(path)['EventNtuple/ntuple']

split, unsplit = {}, []
for k in tree.keys():
    if '/' in k:
        parent, sub = k.split('/', 1)
        split.setdefault(parent, []).append(sub)
    elif k not in split:
        split.setdefault(k, [])
for parent, subs in split.items():
    if not subs:
        unsplit.append(parent)
print('SPLIT  :', sorted(p for p, s in split.items() if s))
print('UNSPLIT:', sorted(unsplit))
```

Then pick the access pattern from 1bis.2 / 1bis.3 accordingly. **Never
guess** — the partition is file-dependent.

### 1bis.5 Quick decision table

| What you have                                 | Use                                                    |
|-----------------------------------------------|--------------------------------------------------------|
| Split parent, sub-name `parent.field`         | `tree['parent.field'].array()` *or* attribute via `tree['parent'].array()['parent.field']` |
| Split parent `evtinfo` / `evtinfomc` / `hitcount` (sub-name is bare field) | `tree['evtinfo/run']` *or* `tree['evtinfo'].array().run` |
| Nested split (`crvsummarymc/pos/...`)         | `/` between split levels, `.` inside an unsplit blob   |
| Unsplit parent (`trksegs`, `trkhits`, `trkmcsim`, `evtwt.`, `tcnt.*`, `trig_*`, ...) | `arr = tree['parent'].array(); arr.field.subfield`     |
| `tree.arrays([...])` batch read               | Each name must be a *real* key (split-leaf or unsplit-blob), never an unsplit subfield |

### 1bis.6 Membership tests vs. lookup — they are NOT symmetric

uproot is permissive on **lookup** (`tree[name]`,
`tree.arrays([name])`): it will accept an unprefixed split-leaf
name like `'trk.nactive'` and resolve it to the underlying
`'trk/trk.nactive'`. It is **strict** on **membership** (`name in
tree`, `name in tree.keys()`, iteration over `tree.keys()`):
those return / contain only the *full* keys exactly as TFile
stores them, which for split branches means the directory-prefixed
form `'parent/parent.field'` (or `'parent/field'` for the
`evtinfo` family).

Concretely:

```python
'trk/trk.nactive' in tree.keys()    # True
'trk.nactive'     in tree.keys()    # False  (!!) — even though tree['trk.nactive'] works
'trk'             in tree.keys()    # True   (the parent split-record is also listed)

'evtinfo/run'     in tree.keys()    # True
'evtinfo.run'     in tree.keys()    # False
'evtinfo/evtinfo.run' in tree.keys()# False  (no 'evtinfo.run' sub-leaf exists)

'trksegs'         in tree.keys()    # True   (unsplit blob — single key)
'trksegs.sid'     in tree.keys()    # False  (sid is an awkward field, not a TLeaf)
```

**Implication for guard code.** When you precheck branch presence
before reading (the skill recommends this — see Section 2 and the
checklist in Section 4), you must use the *full* key form, not
the dotted shorthand. A common bug is:

```python
# WRONG — this falsely reports `trk.pdg` as missing because the
# membership test sees only the directory-prefixed key.
required = ['trk.pdg', 'trkcalohit.active', 'crvcoincs.time']
missing  = [n for n in required if n not in tree.keys()]   # all "missing"!
```

Correct patterns:

```python
keys = set(tree.keys())

# (a) Test against the full directory-prefixed name.
required_full = [
    'trk/trk.pdg',
    'trkcalohit/trkcalohit.active',
    'crvcoincs/crvcoincs.time',
    'trkhits',         # unsplit
    'trksegs',         # unsplit
]
missing = [n for n in required_full if n not in keys]

# (b) Or test parent presence + sub-leaf presence separately.
def has_split_leaf(tree, parent, sub):
    # `sub` is the bare leaf basename, e.g. 'trk.pdg' for parent='trk'
    return f'{parent}/{sub}' in tree.keys()

assert has_split_leaf(tree, 'trk', 'trk.pdg')
assert has_split_leaf(tree, 'evtinfo', 'run')        # bare-name family

# (c) Or just attempt the read inside try/except KeyInFileError.
import uproot
try:
    pdg = tree['trk.pdg'].array()        # lookup is permissive
except uproot.exceptions.KeyInFileError:
    pdg = None
```

A quick helper that mirrors uproot's lookup leniency for
membership tests:

```python
def branch_exists(tree, name):
    """True iff `name` is reachable via tree[name].array(), accepting
    both 'parent.field' and 'parent/parent.field' forms, and bare
    unsplit-blob names."""
    keys = tree.keys()
    if name in keys:
        return True
    # split-leaf shorthand: try every '<parent>/<name>'
    for k in keys:
        if k.endswith('/' + name):
            return True
    return False
```

**Rule of thumb.** If you intend to test a name with `in`, either
spell out the directory-prefixed key, or route the test through
`branch_exists(...)` above — never assume `tree.keys()` contains
the unprefixed leaf shorthand.

### 1bis.7 Quick decision table — repeated for membership tests

| Goal                                 | Use                                                            |
|--------------------------------------|----------------------------------------------------------------|
| Read a split leaf                    | `tree['parent.field']` *or* `tree['parent/parent.field']` (both OK) |
| Test a split leaf is present         | `'parent/parent.field' in tree.keys()` (the dotted shorthand is *not* listed) |
| Read / test a `evtinfo`-family leaf  | Read: `tree['evtinfo/run']` or whole-record. Test: `'evtinfo/run' in tree.keys()` |
| Read / test an unsplit blob          | `tree['trksegs'].array()` / `'trksegs' in tree.keys()`         |
| Test an unsplit *sub*field           | Not possible via keys; must read the blob and inspect `.fields` |

---

## 2. RULE: do not hallucinate branches

> **A physical observable named by the user must map onto a concrete
> function of the branches listed above. If you cannot derive it from
> the listed branches, say so explicitly and ask for clarification —
> do not invent a branch name.**

Concrete guidance:

1. **Always inspect the file first.** Before writing analysis code,
   run:
   ```python
   import uproot
   f = uproot.open(path)
   tree = f["ntuple"]
   tree.show(name_width=60, typename_width=40)   # or tree.keys()
   ```
   and confirm that every name you intend to use is in
   `tree.keys()`. A branch may be absent because the corresponding
   fhicl flag (`FillMCInfo`, `FillHitInfo`, `FillCRVCoincs`,
   `FillCaloClusters`, `FillTimeClusterInfo`, `FillHelixInfo`,
   `FillTriggerInfo`, etc.) was off, or because the configured
   `<b>` prefixes differ.

2. **Common observables and how to build them — only from real
   branches.** When the user asks for any of the following, use the
   formula given (not an invented branch):

   | User says | Build it from |
   |---|---|
   | "track momentum at the tracker entrance" | filter `<b>segs` by `sid == SurfaceId::TT_Front` (`sid` is an int code; ask if unknown) and take `sqrt(mom.fCoordinates.fX**2 + fY**2 + fZ**2)` |
   | "track p_T" / "p_z" | `sqrt(mom.fX**2 + mom.fY**2)` / `mom.fZ` from `<b>segs` |
   | "azimuth / polar angle of segment" | from `<b>segs.mom` components |
   | "track has a calo cluster" | `<b>calohit.active == True` (or `<b>.nseg > 0` is *not* equivalent — do not substitute) |
   | "Loop-helix radius / lambda" | `<b>segpars_lh.rad` / `.lam` (only if FitType=LoopHelix) |
   | "TANL / d0 (central helix)" | `<b>segpars_ch.tanDip` / `.d0` (only if FitType=CentralHelix) |
   | "track χ²/ndof" | `<b>.chisq / <b>.ndof` |
   | "fit consistency" | `<b>.fitcon` (already a probability) |
   | "active hits per track" | `<b>.nactive` (scalar) or `ak.sum(<b>hits.dactive, axis=2)` (from hit-level) |
   | "energy deposited in calo cluster" | `caloclusters.energyDep_` |
   | "CRV PEs" | `crvcoincs.PEs` |
   | "MC true PDG of best-matched primary" | `<b>mcsim.pdg[..., 0]` (`rank=0` is the best match) |
   | "MC true momentum" | `sqrt(<b>mcsim.mom.fCoordinates.fX**2 + ...)` |
   | "trigger fired path X" | `tree["trig_X"].array()` — only if that exact branch exists |

3. **Never** refer to branches such as `track.pT`, `track.eta`,
   `event.weight`, `mc.true_p`, etc. unless they appear verbatim in
   `tree.keys()`. They do not.

4. **Document derivations** in a comment when you write code, e.g.
   `# pT from <b>segs.mom (XYZVectorF) at first segment`.

---

## 3. Building boolean masks across (mis-)aligned branches

### 3.1 Recipe

Boolean masks must live at the dimensional level of the array you
want to *index*. Cuts defined at a coarser level (e.g. event-level
cut applied to per-track data) must be **broadcast down**; cuts
defined at a finer level (e.g. per-segment cut applied to per-track
selection) must be **reduced up** with `ak.any` / `ak.all` /
`ak.sum`.

The general procedure:

```
target_level  = level you want the final mask to live at
for each cut c:
    c_level = native level of c
    if c_level == target_level:    use as-is
    if c_level <  target_level:    broadcast (just use it; ak left-broadcasts)
    if c_level >  target_level:    reduce via ak.any / ak.all / ak.sum
combine with &, |, ~  (parentheses required because of operator precedence)
```

### 3.2 Reusable helper module

Save the following as `eventntuple_masks.py` and import it; it
encodes the rules above and refuses to combine arrays whose
*outer* dimensions differ.

```python
# eventntuple_masks.py
"""Helpers for building boolean masks over a Mu2e EventNtuple
read with uproot+awkward. All functions assume the arrays come
from a single events.arrays(...) (or per-branch reads) call so
that outer length == N_evt is the same everywhere."""

import awkward as ak
import numpy as np

def depth(a):
    """Number of `var` dimensions in an awkward array (excluding
    the outer event axis). 0 = event-level scalar, 1 = per-track
    (L1), 2 = per-track-per-thing (L2), 3 = L3."""
    t = ak.type(a)
    # walk the type tree, counting list/var nodes
    s = str(t)
    return s.count("var")

def at_level(mask, level, *, mode="any"):
    """Reduce a mask UP to the requested level.
    mode: 'any' (logical OR over inner dims), 'all' (AND), or
          'sum>=k' style — implement with ak.sum directly.
    """
    d = depth(mask)
    if d == level:
        return mask
    if d < level:
        # broadcasting from coarser to finer: ak handles it for
        # arithmetic ops, but for masks we want the user to apply
        # them directly to a finer array; just return as-is.
        return mask
    # d > level: reduce
    out = mask
    while depth(out) > level:
        axis = depth(out)  # innermost var axis
        if mode == "any":
            out = ak.any(out, axis=axis)
        elif mode == "all":
            out = ak.all(out, axis=axis)
        else:
            raise ValueError(f"mode must be 'any' or 'all', got {mode!r}")
    return out

def combine(*masks, op="and", target_level=None):
    """Combine masks by elementwise AND / OR after aligning depths.

    If target_level is None, defaults to the max depth among the
    inputs (so coarser masks broadcast down). Cuts that are
    strictly finer than target_level are reduced with ak.any
    (use at_level beforehand if you want ak.all instead).
    """
    if target_level is None:
        target_level = max(depth(m) for m in masks)
    aligned = []
    for m in masks:
        d = depth(m)
        if d > target_level:
            m = at_level(m, target_level, mode="any")
        aligned.append(m)
    if op == "and":
        out = aligned[0]
        for m in aligned[1:]:
            out = out & m
    elif op == "or":
        out = aligned[0]
        for m in aligned[1:]:
            out = out | m
    else:
        raise ValueError("op must be 'and' or 'or'")
    return out

def apply_mask(arr, mask):
    """Apply a mask of any depth <= depth(arr) to arr."""
    da, dm = depth(arr), depth(mask)
    if dm > da:
        raise ValueError(
            f"mask depth {dm} exceeds array depth {da}; "
            "reduce the mask with at_level(mask, {da}, mode=...) first"
        )
    return arr[mask]
```

### 3.3 Worked examples

```python
import uproot, awkward as ak, numpy as np
from eventntuple_masks import depth, at_level, combine, apply_mask

f    = uproot.open("nts.owner.dataset.version.sequencer.root")
tree = f["EventNtuple/ntuple"]   # path may differ; check f.keys()

# Configured prefix for THIS file is "trk" (confirm by inspecting tree.keys()).
# Mixed access pattern, following Section 1bis:
#  * split branches with parent-prefixed sub-names: dotted-leaf access OK
#  * `evtinfo`: subnames are bare; use 'evtinfo/run' or whole-record + .run
#  * unsplit branches (trksegs, trksegpars_lh, ...): read whole branch, then
#    use awkward attribute access for fields and subfields.
arrs = tree.arrays([
    "evtinfo/run", "evtinfo/event",       # split, bare sub-names
    "trk.nactive", "trk.fitcon", "trk.pdg",  # split, parent-prefixed
    "crvsummary/totalPEs",                # split, bare sub-name
    "trksegs",                            # UNSPLIT: take whole record
])

segs = arrs["trksegs"]                    # var * var * record

# ---------- per-segment derived quantities (depth 2) ----------
px = segs.mom.fCoordinates.fX
py = segs.mom.fCoordinates.fY
pz = segs.mom.fCoordinates.fZ
pmag_seg = np.sqrt(px**2 + py**2 + pz**2)

# ---------- masks at different native levels ----------
m_event = arrs["crvsummary/totalPEs"] < 5                              # depth 0
m_track = (arrs["trk.nactive"] >= 20) & (arrs["trk.fitcon"] > 1e-3)   # depth 1
m_seg   = (segs.sid == 0) & (pmag_seg > 95) & (pmag_seg < 115)         # depth 2

# ---------- combine into a per-track mask ----------
# The seg-level cut "track has at least one good segment" reduces
# with ak.any to depth 1; the event cut broadcasts down.
m_track_combined = combine(m_event, m_track, m_seg, op="and",
                           target_level=1)

# Use it to select tracks
good_pdg = apply_mask(arrs["trk.pdg"], m_track_combined)

# ---------- combine into an event-level mask ----------
m_event_combined = combine(m_event, m_track, m_seg, op="and",
                           target_level=0)
# This event-level mask is True iff: low CRV activity AND
# at least one track passes the track cut AND has at least one
# segment passing the segment cut.
selected_runs = arrs["evtinfo/run"][m_event_combined]

# ---------- combine into a per-segment mask ----------
# All cuts must be satisfied at the segment level.
m_seg_combined = combine(m_event, m_track, m_seg, op="and",
                         target_level=2)
selected_pmag = apply_mask(pmag_seg, m_seg_combined)
```

### 3.4 Cross-collection references (calo, CRV→track)

When you must cut on a branch that lives in a *different* event-level
list (e.g. select `calohits` whose parent `caloclusters.energyDep_ >
50`), use the explicit integer index branches stored in the ntuple:

```python
clu_E   = arrs["caloclusters.energyDep_"]        # var per event
hit_idx = arrs["calohits.clusterIdx_"]           # var per event, int -> caloclusters
hit_E_of_parent = clu_E[hit_idx]                 # gather, now aligned to calohits
m_hit = hit_E_of_parent > 50.0
```

Do **not** try to align `caloclusters` and `calohits` positionally
— their lengths per event are different.

### 3.5 Pitfalls

* `ak.Array` boolean ops require `&`, `|`, `~` with parentheses;
  `and`, `or`, `not` will raise.
* `np.sqrt`, `np.abs`, etc. work on `ak.Array`s. Use them in
  preference to writing manual loops.
* When a branch is absent (because the producing flag was off),
  `tree.arrays([...])` will raise; catch with
  `if name in tree: ...` or filter via `tree.keys(filter_name=...)`.
* `XYZVectorF` is read either as a record with subfields
  `fCoordinates.fX/fY/fZ` *or* (with appropriate behaviors)
  as a single record — uproot's default returns the nested
  record. Always check `arr.type` if unsure.
* Segments inside `<b>segs` are not guaranteed to be sorted;
  if you want the entrance segment use a `sid == <code>` cut,
  not `[..., 0]`.
* `<b>mcsim` is sorted by genealogy `rank`; `[..., 0]` is the
  best match. This is the *one* place where positional
  indexing into an L2 inner axis is meaningful.

---

## 4. Minimal checklist before writing analysis code

1. [ ] Open the file, list `tree.keys()`, confirm every branch you
       plan to use is present.
2. [ ] Identify the configured track prefixes (`de`, `ue`, `dm`,
       ...) — do not hard-code `de`.
3. [ ] For every observable the user requests, write a comment
       mapping it to actual branches; refuse / clarify if no
       mapping exists.
4. [ ] Decide the target dimensional level of your final mask.
5. [ ] Build per-level masks, then combine with the helper above
       (or equivalent `ak.any` / `ak.all` reductions).
6. [ ] Apply masks only to arrays of equal-or-greater depth.
