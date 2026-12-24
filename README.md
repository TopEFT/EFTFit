# EFTFit
This repository holds the custom files needed to run a EFT fit topcoffea datacards.


## From a portable TOP26006_v2 IM package to the workspace selected by EFTFit

Choose one IM view before constructing anything. Read that view's README,
`package-provenance.json`, inventory and `combined_mapping_manifest.json`.
Use the [TOPEFT package guide](https://github.com/TopEFT/topeft/blob/master/docs/how_to/datacard_packages.md)
for package integrity, origin and observation. Internal certification establishes
internal integrity; it does not establish conversion or downstream EFT response.
Check whether the stored observation is real data or Asimov and respect the
analysis blinding decision: the name `data_obs` alone cannot distinguish them.

The combined view contains separate Run 2 and Run 3 cards. The standardized
view renames nuisances from that combined parent; it is an alternative input,
not another statistical population. Never add the two views or rename the
standardized view again. In the Suppressed Tau OFF delivery the near-nominal
Tau-variation filter is disabled; applicable nuisance variations remain.
Make a complete, separate, recipient-writable copy of the chosen view, preserving
all cards, ROOT files, configuration, scalings and provenance. Verify the copy
against its inventory and origin, including ROOT identities. Keep originals
unchanged. A historical absolute root in a manifest does not select your cwd.

Follow [environment](#im-environment), [ordered combination](#im-ordered-combination),
[conversion and reopening](#im-conversion-and-reopening), then
[consumer selection](#im-consumer-selection). Commands below are examples for
an authorized reader in the stated environment; this documentation supplies no
execution or scientific-selection authority.

### IM environment

This path describes the traditional `py3Combine` implementation at
[`c6e780c`](https://github.com/TopEFT/EFTFit/tree/c6e780c0c1071e0b644d9e9f477486befb5fbd03),
including [text2workspace.sh](Fitter/scripts/text2workspace.sh) and
[EFTFitter.py](Fitter/scripts/EFTFitter.py). A documentation worktree does not
select the code loaded by CMSSW. In a fresh, authorized environment outside
Topcoffea and Conda, use Bash and the following manual setup. Stop on a failed
checkout or build; do not ignore build errors.

```bash
export SCRAM_ARCH=el9_amd64_gcc12
cmsrel CMSSW_14_1_0_pre4
cd CMSSW_14_1_0_pre4/src
cmsenv
git clone https://github.com/cms-analysis/HiggsAnalysis-CombinedLimit.git HiggsAnalysis/CombinedLimit
cd HiggsAnalysis/CombinedLimit
git checkout v10.0.2
cd "$CMSSW_BASE/src"
git clone https://github.com/TopEFT/EFTFit.git EFTFit
cd EFTFit
git checkout c6e780c0c1071e0b644d9e9f477486befb5fbd03
cd "$CMSSW_BASE/src"
git clone https://github.com/cms-analysis/CombineHarvester.git CombineHarvester
cd CombineHarvester
git checkout v3.0.0-pre1
cd "$CMSSW_BASE/src"
scram b
cmsenv
```

Check each command's exit status before proceeding. Record actual revisions,
`SCRAM_ARCH`, `CMSSW_BASE`, `command -v combineCards.py`, `command -v text2workspace.py`,
`command -v root` and `type -a time`. `time` must be available as an executable
on PATH: the script expands a command variable whose first word is `time`.
Verify that the tools and imported `HiggsAnalysis.CombinedLimit.InterferenceModels`
come from this Combine installation, and that the absolute EFTFit script belongs
to the pinned checkout. Re-enter `src` and initialize `cmsenv` in later shells.
The historical master download and `install.sh` below do not pin this setup;
the secondary [test README](Fitter/test/README.md) includes historical submission
recipes. Conversion needs the built Combine/ROOT environment and IM plugin;
fit, retrieval, plotting and batch dependencies are separate from this step.

### IM ordered combination

Work from the root of the verified writable copy of **one** view. The following
Bash fragment stops before overwriting any result, including dangling symlinks.
Keep the same cwd through conversion. Retain stdout/stderr and return codes
separately in your existing execution record.

```bash
set -e
set -o noclobber
test -r ordered_card_inputs.txt
test -r combined_mapping_manifest.json
test -s scalings.json
test ! -e combinedcard.txt
test ! -L combinedcard.txt
test ! -e workspace-masks.root
test ! -L workspace-masks.root
mapfile -t cards < ordered_card_inputs.txt
test "${#cards[@]}" -gt 0
for card in "${cards[@]}"; do
    test -n "$card"
    test -s "$card"
done
printf '%s\n' "${cards[@]}"
combineCards.py "${cards[@]}" > combinedcard.txt
test -s combinedcard.txt
```

Before conversion, compare the printed argv, all mapping rows and resulting
`bin`/`process` lines, and check every `shapes` file reference and its ROOT
objects. In [Combine v10.0.2 combineCards.py](https://github.com/cms-analysis/HiggsAnalysis-CombinedLimit/blob/v10.0.2/scripts/combineCards.py),
relative shapes paths acquire the card's directory prefix. Preserve the full
copy; moving only `combinedcard.txt` can break its shapes references.
Do not substitute a glob, explicit label, filter or sorted list.

For this full pair, each list contains 258 one-category cards: 129 Run 2,
then 129 Run 3. With no explicit labels, one-category argument N becomes
`chN` (counting from one). Join `combined_order_index`, `era`, `physical_name`,
`per_era_chN`, `combined_chN`, `destination_txt_name` and `destination_root_name`
against the actual list, not just its length. Row 162 is
`cards/Run3_ttx_multileptons-2lss_p_1tau_offZ_6j_lj0pt.txt`, Run 3 `ch33`,
combined `ch162`; row 33 is Run 2. Swapping those rows preserves 258 channels
while associating responses with the wrong categories. Sorting full paths
happens to match this input, but the list owns the order. The historical
`ttx_multileptons-*.txt` glob below does not select these Run-prefixed names.
Never combine multiple observables for the same category: that double-counts
its statistical information.

IM looks up scaling by `(channel, process)`. Preserve each record's parameter
order, coefficient order and bin order relative to its card's nominal template.
Global JSON record-group order may differ from older exports without changing
that association; this freedom does not extend to card argument order.
A required signal without a matching record can lack external EFT response.
Conversely, the [IM plugin](https://github.com/cms-analysis/HiggsAnalysis-CombinedLimit/blob/v10.0.2/python/InterferenceModels.py)
prepares parameters before skipping records whose pair was never found.
Do not automatically remove extra records or ROOT keys, zero responses, or
drop applicable nuisance directions. This accepted pair has 1,548 records,
six per target: 1,544 have process columns and four `tHq_sm` records at
ch162, ch173, ch177 and ch178 do not. Its 78 extra ROOT keys in 23 targets,
including a ch17 `convs_sm` variation without a column (renamed in standardized),
are retained input features, not requirements for other packages.

`config/TOP_26_006.yml` distinguishes 26 scientific coefficients and 10 technical
coefficients intended to be fixed to zero. The script reads the JSON, not this
YAML. An attached configuration is not evidence of actual values, free/fixed
status or ranges; check those in the produced and consumed model.

### IM conversion and reopening

With the same cwd, verify the absolute script and its revision, then run it
using Bash. The pinned script takes `combinedcard.txt` and same-view
`scalings.json`, selects
`HiggsAnalysis.CombinedLimit.InterferenceModels:interferenceModel` with
`--PO scalingData=scalings.json`, enables `--channel-masks` and writes
`workspace-masks.root`. It also requests verbose output and unlimited stack.

```bash
im_script="$CMSSW_BASE/src/EFTFit/Fitter/scripts/text2workspace.sh"
test -r "$im_script"
test ! -e workspace-masks.root
test ! -L workspace-masks.root
bash "$im_script"
test -s workspace-masks.root
sha256sum workspace-masks.root
```

Record the actual exit code and log before judging success. Older versions of
the script wrote `workspace.root` without channel masks; neither that filename
nor a count of 258 proves this conversion. Open the exact new output directly
with ROOT, independently of the historical `workspace_reader.C` and without a
fit. For example, from the same cwd:

```cpp
// In root -l, with the built Combine libraries available:
auto f = TFile::Open("workspace-masks.root", "READ");
if (!f || f->IsZombie()) throw std::runtime_error("Invalid output");
auto w = dynamic_cast<RooWorkspace*>(f->Get("w"));
if (!w) throw std::runtime_error("Missing RooWorkspace w");
auto mc = dynamic_cast<RooStats::ModelConfig*>(w->obj("ModelConfig"));
if (!mc || !mc->GetPdf()) throw std::runtime_error("Missing model");
auto pdf = dynamic_cast<RooSimultaneous*>(mc->GetPdf());
if (!pdf) throw std::runtime_error("Inspect unexpected PDF structure");
auto channels = pdf->indexCat().typeIterator();
int count = 0;
while (auto channel = channels->Next()) {
    std::string name = channel->GetName();
    auto mask = w->var(("mask_" + name).c_str());
    if (!mask) throw std::runtime_error("Missing channel mask");
    std::cout << name << " " << mask->GetName() << " "
              << mask->getVal() << " " << mask->isConstant() << std::endl;
    ++count;
}
std::cout << "Actual channels: " << count << std::endl;
```

Compare the **set of channel labels** to the mapping and check every
`mask_chN` association and value, rather than relying on `count` alone. A newly
available mask starts at zero: the channel still contributes to the likelihood.
A nonzero mask excludes its channel's contribution. This structural check does
not qualify EFT response. That needs the actual signal/functions, binning,
nuisances, parameter values/free-or-fixed status/ranges and effective dataset.
No fit is required merely to build and reopen a workspace.

### IM consumer selection

In this revision `batch1DScanEFT(workspace=...)` forwards its workspace to
`gridScan`, which sets `wsname` and passes it as `combineTool.py -d wsname`.
Its default `EFTWorkspace.root` and the historical example `wps.root` below do
not select the output above. For a supplied string without `/afs/`, gridScan
first tries `$CMSSW_BASE/src/EFTFit/Fitter/test/` plus that string; only when
that file is absent does it use the supplied string. Even an absolute path
is subject to this prefix attempt. For `/afs/` inputs this code does not
initialize `wsname` in that branch: do not assume universal path handling.
Stop and seek a separately authorized consumer correction if needed.

Before any separately authorized consumer invocation, identify its actual cwd
and supplied string, reproduce that exact resolution rule, and compare the
resolved file's canonical path and SHA-256 to the reopened conversion output.
For example, in the consumer's intended cwd, compare without running EFTFitter:

```bash
produced="$(realpath workspace-masks.root)"
supplied="$produced"  # the exact future workspace argument
case "$supplied" in *'/afs/'*) echo 'Unsupported resolution branch'; exit 1;; esac
prefixed="$CMSSW_BASE/src/EFTFit/Fitter/test/$supplied"
resolved="$supplied"
if test -e "$prefixed"; then resolved="$prefixed"; fi
test -f "$resolved"
test "$(realpath "$resolved")" = "$produced"
sha256sum "$produced" "$resolved"
cmp -s "$produced" "$resolved"
```

Retain the conversion digest and require it to match both current digests;
canonical-path equality alone does not show that bytes stayed unchanged.
Inspect the resulting `-d` argument as well. An identically named file in `Fitter/test`
can win; if identities do not agree, stop. Do not execute a scan to discover
which file would be selected.

For an already-authorized physical category selection, `channel_masks=['ch162']`
(or `['mask_ch162']`) builds `mask_ch162=1` and adds it to `--freezeParameters`
in `batch1DScanEFT`. Verify the mapped physical category, actual parameter,
value and freezing in the effective invocation. This is distinct from the
legacy `mask` argument and from an available zero-valued mask. This example
explains the mechanism; it does not choose a category to exclude or establish
a successful fit. The configured workflow on later branches has its own
workspace-build receipt and procedure; it is not the traditional API here.

Keep view/provenance identities, ordered argv, cwd, revisions, logs and separate
exit codes, resulting card, produced/reopened ROOT and actual consumer input
identity in your existing record. Before resumption reconcile the last identified
effect. Redirection may have left an empty card; a stale ROOT can have the same
channel count as the new one. Reuse completed phases with unchanged inputs.
An uncertain outcome does not authorize overwrite, deletion or switching to
another directory to bypass a collision.

## Historical installation alternatives
To quickly install this repo, simply run:<br>
`wget -O - https://raw.githubusercontent.com/TopEFT/EFTFit/master/install.sh | sh`<br>
NOTE: This will install the TopEFT custom CombineHarvester fork. If you need to use `-s -1` as implemented in combine, you'll need to install the main CombineHarvester repo.

### Setting up
 
  In order to run combine, you will need to get the appropriate CMSSW release and to clone several repositories.

#### Set up the CMSSW release
Install CMSSW_14_1_0_pre4 ***OUTSIDE OF YOUR TOPCOFFEA DIR AND NOT IN CONDA***
```
export SCRAM_ARCH=el9_amd64_gcc12
cmsrel CMSSW_14_1_0_pre4
cd CMSSW_14_1_0_pre4/src
cmsenv
```

#### Get the Combine repository
Currently working with tag `v10.0.2`:

```
git clone git@github.com:cms-analysis/HiggsAnalysis-CombinedLimit.git HiggsAnalysis/CombinedLimit
cd HiggsAnalysis/CombinedLimit/
git fetch origin
git checkout v10.0.2
cd -
scramv1 b clean; scramv1 b
```

#### Get the EFTFit repository
```
cd $CMSSW_BASE/src/
git clone https://github.com/TopEFT/EFTFit.git EFTFit
cd EFTFit
git checkout py3Combine
scramv1 b clean; scramv1 b
```

#### Get the CombineHarvester repository
This historical recipe refers to the CombineHarvester fork. For the pinned IM environment above use the stated version and stop on build errors.

```
git clone git@github.com:cms-analysis/CombineHarvester.git
cd CombineHarvester
git checkout v3.0.0-pre1
scramv1 b clean; scramv1 b
```


### Historical fitting recipes

The examples below retain earlier TOP-22-006/AAC usage. For portable IM inputs, use the ordered path above; the glob and workspace aliases here do not identify that output.

Now we can actually run combine to perform the fits.

#### Running the fits
- Inside of `CMSSW_14_1_0_pre4/src/` (wherever you have it installed), run
  ```
  unset PYTHONPATH
  unset PERL5LIB
  cmsenv
  ```
- Enter `CMSSW_14_1_0_pre4/src/EFTFit/Fitter/test`
- Copy all .txt and .root files created by `python analysis/topEFT/datacard_maker.py` (in the `histos` directory of your toplevel topcoffea directory)
- Run `combineCards.py` to merge them all into one txt file. **DO NOT** merge multiple variables for the **same** channel, as this would artifically double the statistics!
  - E.g. `njets` only: `combineCards.py ttx_multileptons-*{b,p,m}.txt > combinedcard.txt`
  - E.g. `ptbl` for all categories _but_ `3l off-shell Z` (using `HT` instead): `combineCards.py ttx_multileptons-2lss_*ptbl.txt ttx_multileptons-3l_onZ*ptbl.txt ttx_multileptons-3l_*_offZ_*ht.txt ttx_multileptons-4l_*ptbl.txt > combinedcard.txt`
  - TOP-22-006 selection (old mehtod): `combineCards.py ttx_multileptons-{2,4}*lj0pt.txt ttx_multileptons-3l_{p,m}_offZ*lj0pt.txt ttx_multileptons-3l_onZ_1b_*ptz.txt ttx_multileptons-3l_onZ_2b_{4,5}j*ptz.txt ttx_multileptons-3l_onZ_2b_{2,3}j*lj0pt.txt > combinedcard.txt`
  - TOP-22-006 selection (new mehtod): The latest tools should produce the correct lj0pt or ptz datacards for the corresponding categoes. Therefore, you can simply run: `combineCards.py ttx_multileptons-*.txt > combinedcard.txt`
- NOTE: combine uses a lot of recursive function calls to create the workspace. When running with systematics, this can cause a segmentation fault. You must run `ulimit -s unlimited` once per session to avoid this.
- Run the following command to generate the workspace file with interference model by default:
    ```
    time source ../scripts/text2workspace.sh
    ```
    You can open `text2workspace.sh` to change physics model to AAC.

- Run combine with our EFTFit tools
  - Example:
    ```
    python3 -i ../scripts/EFTFitter.py
    fitter.batch1DScanEFT(basename='.081921.njet.ptbl.Float', batch='condor', workspace='wps.root', other=['-t', '-1'])
    ```
  - Once all jobs are finished, run the following (again inside `python -i ../scripts/EFTFitter.py`) to collect them in the `EFTFit/Fitter/fit_files` folder: 
    ```
    fitter.batchRetrieve1DScansEFT(basename='.081921.njet.ptbl.Float', batch='condor')
    ````

#### Plot making

To make simple 1D plots, use:
```
python3 -i ../scripts/EFTPlotter.py
plotter.BatchOverlayLLPlot1DEFT(basename1_lst=['.EFT.SM.Float'], basename2_lst=['.EFT.SM.Freeze'], wcs=[], log=False, final=False, titles=['Others profiled', 'Others fixed to SM'])
```
To make comparison plots (e.g. `njets` vs. `njets+ptbl`):
```
python3 -i ../scripts/EFTPlotter.py
plotter.BestScanPlot(basename_float_lst='.081721.njet.Float', basename_freeze_lst='.081821.njet.ptbl.Float', filename='_float_njet_ptbl', titles=['N_{jet} prof.', 'N_{jet}+p_{T}(b+l) prof.'], printFOM=True)
```
## Steps for reproducing the "official" TOP-22-006 workspace:
1. Combine the cards: Inside of the EFTFit repo, copy the relevant cards (`.txt` files) and templates (`.root` files) for the categories that you want to make a worksapce for into the same directory. For the TOP-22-006 results, this should correspond to the appropriate mix-and-match combination of `ptz` and `lj0pt` that can be obtained with the `datacards_post_processing.py` script (as explained in the "To reproduce the TOP-22-006 histograms and datacards" section of the `topcoffea` readme). Then from within this directory (that contains only the relevant cards/templates _and no extraneous cards/templates_), run `combineCards.py ttx_multileptons-*.txt > combinedcard.txt` to make a combined card. 
1. Copy your selected WC file that was made with your cards (called `selectedWCs.txt`) to somewhere that is accessible from where you will be running the `text2workspace` step.  
1. Make the workspace by running the following command. Note that this command can take ~2 hours up to about ~8 hours or more (depending on where it is run). 

    ```
    text2workspace.py combinedcard.txt -o yourworkspacename.root -P EFTFit.Fitter.AnomalousCouplingEFTNegative:analiticAnomalousCouplingEFTNegative --X-allow-no-background --for-fits --no-wrappers --X-pack-asympows --optimize-simpdf-constraints=cms --PO selectedWCs=/path/to/your/selectedWCs.txt
    ```


# Making impact plots
Impact plots must be done in three stages:
### Initial fit
Run 
```python3
fitter.ImpactInitialFit(workspace='ptz-lj0pt_fullR2_anatest17_noAutostats_withSys.root', wcs=[])
```
to produce the initial fits. A blank `wcs` will run over all WCs.
### Nuisance fit
Run 
```python3
fitter.ImpactNuisance(workspace='ptz-lj0pt_fullR2_anatest17_noAutostats_withSys.root', wcs=[])
```
to fit each NP. A blank `wcs` will run over all WCs.
### Produce plots
Run 
```python3
fitter.ImpactCollect(workspace='ptz-lj0pt_fullR2_anatest17_noAutostats_withSys.root', wcs=[])
```
to collect all jobs and create the final pdf plots. A blank `wcs` will run over all WCs.


# Making postfit
Note: If you are making Asimov data postfit, the best way to approach this is to simply create a seperate Asimov workspace with only Asimov datacards and perform the exact same steps in this section. (For topeft analysis group, turn off `--unblind` option to obtain Asimov datacards)
1. Copy your workspace into `/Fitter/test` directory, make sure you activate `cmsenv`
### Making the postfit root file
2. In `Fitter/test` run `MultidimFit` to make postfit for the workspace `wsp.root` with the following command:
```
time combine --algo none --cminPreScan --cminDefaultMinimizerStrategy=0 -P ctW --trackParameters ctW,ctZ,ctp,cpQM,ctG,cbW,cpQ3,cptb,cpt,cQl3i,cQlMi,cQei,ctli,ctei,ctlSi,ctlTi,cQq13,cQq83,cQq11,ctq1,cQq81,ctq8,ctt1,cQQ1,cQt8,cQt1 --floatOtherPOIs 1 --setParameters ctW=0,ctZ=0,ctp=0,cpQM=0,ctG=0,cbW=0,cpQ3=0,cptb=0,cpt=0,cQl3i=0,cQlMi=0,cQei=0,ctli=0,ctei=0,ctlSi=0,ctlTi=0,cQq13=0,cQq83=0,cQq11=0,ctq1=0,cQq81=0,ctq8=0,ctt1=0,cQQ1=0,cQt8=0,cQt1=0 -M MultiDimFit -d wsp.root -v 2 --saveFitResult -n multidimfit
```
A file named `multidimfit.root` will be made in the `Fitter/test` directory.
### Constructing postfit for all signal regions with condor
3. Add the file `multidimfit.root` to `../../script/structMaker.C`, and change option `do_postfit` to `true` in the script.
4. Open `../../condor/submit` script then queue the corresponding number of signal regions, which is 11 for top22-006. (Make sure all the necessary scripts to run condor have the correct directory to eventually point to your `../../script/structMaker.C`.)
5. In `Fitter/test` directory, make a new directory called `fit_results`, and inside, make `SR_postfit` and `SR_sum_postfit` two directories. (The scripts are set already to read these directories otherwise it would fail the command.)
6. Make a directory in `fit_results` called `condor/logs`.
7. Run the condor jobs through:
```
condor_submit ../../condor/submit
```
8. When the jobs are finished, there will be 11 (or whatever number of signal regions your analysis has) SR files in `SR_postfit`, and the same number of files in `SR_sum_postfit`. (Note that file naming would start from zero)
### Making the SR plots
9. Go into `test/fit_results` directory, and run:
```
root -b -l -q '../../scripts/plot_maker.C("")'
```
The corresponding plots will be made in `fit_results/plots`

### Changing WCs to other values
For step 2. the command is used to fit all WCs = 0 case. If you want to set certain WC value to non-zero, simply change `--setParameters` option. 
