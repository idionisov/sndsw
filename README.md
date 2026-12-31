sndsw
=====

<!-- markdown-toc start - Don't edit this section. Run M-x markdown-toc-refresh-toc -->
**Table of Contents**

- [Introduction](#introduction)
    - [Contact and communication](#contact-and-communication)
    - [Branches](#branches)
- [Build instructions](#build-instructions)
    - [Introduction to `aliBuild`](#introduction-to-alibuild)
    - [On lxplus or systems with CVMFS](#on-lxplus-or-systems-with-cvmfs)
    - [On systems without access to CVMFS](#on-systems-without-access-to-cvmfs)
- [Run instructions](#run-instructions)
    - [Use cases covered by `run_simSND.py`](#use-cases-covered-by-run_simsndpy)
    - [Digitization of MC data](#digitization-of-mc-data)
    - [Converting raw data to sndsw format](#converting-raw-data-to-sndsw-format)
    - [Example scripts for accessing the raw data and making histograms](#example-scripts-for-accessing-the-raw-data-and-making-histograms)
    - [simple 2d event display with Scifi tracking](#simple-2d-event-display-with-scifi-tracking)
- [Development](#development)
    - [Python code and ROOT 6.40 and newer](#python-code-and-root-640-and-newer)
    - [How to keep branches up to date](#how-to-keep-branches-up-to-date)
    - [How to contribute code](#how-to-contribute-code)
- [Docker Instructions](#docker-instructions)

<!-- markdown-toc end -->

# Introduction

`sndsw` is the software framework of the SND@LHC collaboration. It is based on
the [FairShip](https://github.com/ShipSoft/FairShip) framework developed by the SHiP collaboration which in turn is
based on [FairRoot](https://github.com/FairRootGroup/FairRoot/), making use of the automatic python bindings provided by
PyROOT.

## Contact and communication

If you have questions or problems, please feel free to contact the
@SND-LHC/core-developers. For troubleshooting and development, we plan to discuss on [Mattermost](https://mattermost.web.cern.ch/sndlhc-daq/channels/software-and-analysis).

The [snd-software](mailto:snd-software@cern.ch) mailing list can be used to discuss the software and report issues. Important annoucements will be made there.

The [snd-software-notifications](mailto:snd-software-notifications@cern.ch) mailing list will be used for automated notifications from Github and CI/CD etc..

Both mailing lists are self-subscribe CERN e-groups.

## Branches

<dl>
  <dt><code>master</code></dt>
  <dd>Main development branch.
      All python code is <b>required to be compatible with 3</b>
      Requires aliBuild default <code>release</code>.</dd>
</dl>

# Build instructions

The `aliBuild` family of tools developed by ALICE is used to set up `sndsw` and
its dependencies.

## Introduction to `aliBuild`

The basic commands are the same regardless of whether CVMFS is used:

<dl>
  <dt><code>aliBuild build &lt;package-name&gt; -c snddist</code></dt>
  <dd>Build the package <code>&lt;package-name&gt;</code> (e.g. <code>sndsw</code>) and its dependencies using the recipes and configuration provided by snddist.
  On CVMFS, it is recommended to add <code>--always-prefer-system</code> to ensure packages are used from CVMFS instead of being rebuilt.</dd>
  <dt><code>aliDoctor &lt;package-name&gt;  -c snddist</code></dt>
  <dd>Provide troubleshooting information and hints on which packages can be used from the system for <code>&lt;package-name&gt;</code> and its dependencies.</dd>
  <dt><code>alienv enter &lt;package-name&gt; /latest -c snddist</code></dt>
  <dd>Enter an environment with <code>&lt;package-name&gt;</code> and its dependencies.</dd>
</dl>

For more information on using `aliBuild`, see its
[documentation](https://alisw.github.io/alibuild/) (note: some things are ALICE
specific and will not apply to SND@LHC software).

## On lxplus or systems with CVMFS

On `lxplus` or supported platforms with access to CVMFS, you can do the following:

1. Make sure you can access the SNDLHC CVMFS Repository
    ```bash
    ls /cvmfs/sndlhc.cern.ch
    ```
    Check if your platform is supported for the given release in production.
    The latest release is the recommended one.
    ```bash
    cat /cvmfs/sndlhc.cern.ch/README
    ```
2. Source the `setUp.sh` script
    ```bash
    source /cvmfs/sndlhc.cern.ch/SNDLHC-2025/Oct7/setUp.sh  # recommended latest version
    ```
3. If you don't want to modify the sndsw package, skip step 3:
    ```bash
    git clone https://github.com/SND-LHC/sndsw
    ```
   This gives you by default the master branch of the software. In case, you want to use a specific branch:
    ```bash
    cd sndsw
    git checkout <branch>
    cd ..
    ```
4. Build the software using `aliBuild`
    ```bash
    aliBuild build sndsw -c $SNDDIST --always-prefer-system --default release
    ```
If you exit your shell session and you want to go back working on it, make sure to re-execute the second step.

To load the `sndsw` environment, after you build the software, you can simply use:

5. Load the environment
    ```bash
    alienv enter sndsw/latest
    ```

However, this won't work if you are using HTCondor. In such case you can do:

```bash
eval $(alienv load sndsw/latest --no-refresh)
```

If you modify `sndsw`, simply repeat step 4 from `sndsw`'s parent directory.

## On systems without access to CVMFS

Without CVMFS, aliBuild builds `sndsw` and its dependencies (ROOT, Geant4,
FairRoot, GENIE, Pythia, ...) from source with the recipes in
[snddist](https://github.com/idionisov/snddist). Only a few basic packages come
from the system. Python is not built: it comes from a Python virtual environment
(venv), which also holds aliBuild and the Python modules `sndsw` uses. Use the
newest Python your system offers (3.11 or newer, as required by ROOT 6.42).

The [snddist README](https://github.com/idionisov/snddist#building-sndsw) has
the details. In short:

1. Install the system requirements (a compiler, Perl, Python headers, X11/OpenGL
   headers, Kerberos, ncurses and Environment Modules):
    - Fedora:
        ```bash
        sudo dnf install -y gcc-c++ gcc-gfortran make git curl rsync patch bison flex perl \
          python3.15-devel libX11-devel libXpm-devel libXft-devel libXext-devel \
          mesa-libGL-devel mesa-libGLU-devel krb5-devel ncurses-devel environment-modules
        ```
    - AlmaLinux / RHEL 9 and 10 (everything is in BaseOS/AppStream, no EPEL or CRB needed):
        ```bash
        sudo dnf install -y gcc-c++ gcc-gfortran make git curl rsync patch bison flex perl \
          python3.14-devel libX11-devel libXpm-devel libXft-devel libXext-devel \
          mesa-libGL-devel mesa-libGLU-devel krb5-devel ncurses-devel environment-modules
        ```
        The default `python3` (3.9 on EL9, 3.12 on EL10) is not used. EL9 ships
        GCC 11; see the snddist README if it fails to compile something.
    - Debian/Ubuntu (replace `3.X` with the newest Python your release ships):
        ```bash
        sudo apt install -y g++ gfortran make git curl rsync patch bison flex perl \
          python3.X-dev python3.X-venv libx11-dev libxpm-dev libxft-dev libxext-dev \
          libgl-dev libglu1-mesa-dev libkrb5-dev libncurses-dev environment-modules
        ```

2. Create a working directory and clone [snddist](https://github.com/idionisov/snddist)
   (the recipes) and, if you want to modify it, `sndsw`. A `sndsw` checkout
   next to `snddist` is built as an aliBuild development package, so your local
   changes are compiled.
    ```bash
    mkdir sndlhc && cd sndlhc
    git clone https://github.com/idionisov/snddist.git
    git clone https://github.com/idionisov/sndsw    # optional, add -b <branch> for a branch
    ```

3. Create the Python virtual environment and install aliBuild into it.
   `PY` is the Python you installed in step 1:
    ```bash
    PY=python3.15        # python3.14 on AlmaLinux/RHEL 9 and 10, python3.X on Debian/Ubuntu
    $PY -m venv venv
    source venv/bin/activate
    # python3-config is not part of a venv; point it at the matching Python
    ln -sf "$(command -v $PY-config)" venv/bin/python3-config
    pip install --upgrade pip alibuild
    ```

4. Build (with the venv active):
    ```bash
    aliBuild build sndsw -c snddist --defaults release -j 2
    ```
    The first build takes several hours. ROOT needs about 4 GB of RAM per
    parallel job, so choose `-j` accordingly (`-j 2` on a 16 GB machine).
    If the build is interrupted, run the same command again. Packages that are
    already built are reused, but the interrupted package starts again from the
    beginning. If something fails, `aliDoctor sndsw -c snddist --defaults release`
    shows what is taken from the system and what is missing. The log of a
    failed package is in `sw/BUILD/<package>-latest/log`.

    The Python version of the venv is part of the package hashes: creating the
    venv with another Python version rebuilds everything that depends on Python.

5. Load the environment. aliBuild and `alienv` live in the venv, so activate it
   first. Loading `sndsw` activates the venv it was built with.
    ```bash
    cd sndlhc
    source venv/bin/activate
    alienv enter sndsw/latest
    ```
    From another directory, or in batch jobs (e.g. HTCondor), point `alienv`
    at the aliBuild work directory:
    ```bash
    source /path/to/sndlhc/venv/bin/activate
    export ALIBUILD_WORK_DIR=/path/to/sndlhc/sw
    eval $(alienv load sndsw/latest --no-refresh)
    ```

If you modify `sndsw`, repeat step 4 from the `sndlhc` directory: only `sndsw`
is rebuilt.

# Run instructions

 Set up the bulk of the environment from CVMFS (only for builds on top of
 CVMFS; for a build without CVMFS, activate its venv instead, see step 5 above).

 ```bash
 source /cvmfs/sndlhc.cern.ch/SNDLHC-2025/Oct7/setUp.sh
 ```

 Load your local sndsw environment.

 ```bash
 alienv enter (--shellrc) sndsw/latest
 ```

  ```bash
 python $SNDSW_ROOT/shipLHC/run_simSND.py  --Ntuple  -n 100 -f /eos/experiment/sndlhc/MonteCarlo/FLUKA/muons_up/version1/unit30_Nm.root  --eMin 1.0
 >> Macro finished succesfully.
 ```
 >> Output files are  sndLHC.Ntuple-TGeant4.root (events) and  geofile_full.Ntuple-TGeant4.root  (setup)

 Run the event display:

 ```bash
 python -i $SNDSW_ROOT/macro/eventDisplay.py -f sndLHC.Ntuple-TGeant4.root -g geofile_full.Ntuple-TGeant4.root
 // use SHiP Event Display GUI
 Use quit() or Ctrl-D (i.e. EOF) to exit
 ```
 a) Use the GUI to display  events: SHiP actions / next event

 b) Hovering over trajectory will display additional information :

 c) At python prompt: `sTree.MCTrack.Dump()` will display info about all MC particles

## Use cases covered by `run_simSND.py`

1. Transport muons, output of FLUKA simulation, to TI18 and the detector. Positive and negative muons, up and down crossing angles, exist.
Possible options are setting minimum energy for transporting particles, transport only muons, increase EM cross sections of muons.

 ```bash
 python $SNDSW_ROOT/shipLHC/run_simSND.py  --Ntuple  -n nEvents  -f /eos/experiment/sndlhc/MonteCarlo/FLUKA/muons_up/version1/unit30_Nm.root  --eMin ecut
 ```

2. Muon deep inelastic scattering events, produced with pythia6, and then positioned in TI18 and transported by Geant4:
 ```bash
 python  $SNDSW_ROOT/shipLHC/run_simSND.py  -F --MuDIS -n nEvents -f  /eos/experiment/sndlhc/MonteCarlo/Pythia6/MuonDIS/muonDis_1001.root  --eMin ecut
 ```
3. Neutrino events, produced by GENIE and then positioned in TI18 and transported by Geant4:
 ```bash
 python  $SNDSW_ROOT/shipLHC/run_simSND.py  --Genie -n nEvents -f ...
 ```

## Digitization of MC data

1. Convert MC points to detector hits. Input required, data from simulation together with the geometry file created when running simulation. New objects created are `Digi_ScifiHits` together with `Cluster_Scifi` and `Digi_MuFilterHit`, and in parallel objects to make the link to the original MC points, `Digi_MuFilterHits2MCPoints` and `Digi_ScifiHits2MCPoints`.

 ```bash
 python $SNDSW_ROOT/shipLHC/run_digiSND.py   -f sndLHC.Ntuple-TGeant4.root -g geofile_full.Ntuple-TGeant4.root
 ```

## Converting raw data to sndsw format

1. Runs the calibration procedure and creates `Digi_ScifiHits` and `Digi_MuFilterHit` with signal and time information from SiPM channels.

 ```bash
 python $SNDSW_ROOT/shipLHC/rawData/convertRawData.py -p /eos/experiment/sndlhc/testbeam/scifi-cosmic/ -r 35
 ```
2. For the MuFilter testbeam in H8, a specialized script needs to be used to also synchronize the readout boards.

 ```bash
 python $SNDSW_ROOT/shipLHC/rawData/convertRawData_convertRawData_muTestbeam.py -p /eos/experiment/sndlhc/testbeam/MuFilter/TB_data_commissioning/ -n 5000000  -r 91
 ```
## Example scripts for accessing the raw data and making histograms
1.  For scifi data:
 ```bash
 python $SNDSW_ROOT/shipLHC/rawData/scifiHitMaps.py -p /eos/experiment/sndlhc/testbeam/scifi/sndsw/ -r 1 -g geofile_full.Ntuple-TGeant4.root
 ```

2. For MuFi data:
 ```bash
 python $SNDSW_ROOT/shipLHC/rawData/mufiHitMaps.py -p /eos/experiment/sndlhc/testbeam/MuFilter/TB_data_commissioning/sndsw/ -r 90 -g geofile_full.Ntuple-TGeant4.root
 ```
Two methods implemented, hitMaps(Nev = -1) and eventTime().

## simple 2d event display with Scifi tracking
1. Use method loopEvents(start=0,save=False,goodEvents=False,withTrack=False)
 ```bash
 python $SNDSW_ROOT/shipLHC/scripts/scifiHitMaps.py -p /eos/experiment/sndlhc/testbeam/scifi/sndsw/ -r 1 -g geofile_full.Ntuple-TGeant4.root
 ```

# Development

All packages are managed in Git and GitHub. Please either use the web interface to create pull requests or issues, or [send patches via email](https://git-send-email.io/).

If your changes would also benefit [FairShip](https://github.com/ShipSoft/FairShip), please consider making a pull-request for your changes there. We can then pick up the changes from FairShip automatically.

## Python code and ROOT 6.40 and newer

PyROOT changed in ROOT 6.40 to 6.42 in ways that break existing `sndsw` scripts.
`python/sndswRootCompat.py` restores the old behaviour. It is applied
automatically on the first `import ROOT` by `python/sitecustomize.py`,
because the `sndsw` environment puts `python/` on `PYTHONPATH`. It restores:

- **Object ownership:** objects passed to C++, such as
  `run.SetSink(ROOT.FairRootFileSink(f))`, detectors and tasks, are owned by
  C++ again. Otherwise Python deletes them too and the job crashes. ROOT 6.44
  removes the switch used for this, so new code should release such objects
  explicitly with `ROOT.SetOwnership(obj, False)`.
- **Attribute access:** `f.cbmsim` works again. ROOT 6.42 only supports
  `f["cbmsim"]` or `f.Get("cbmsim")`, which new code should prefer.
- **Integer parameters:** Python integers passed to the detectors'
  `SetConfPar` go to the `Int_t` overload again. Otherwise integer geometry
  parameters read back as 0 and the detectors are built empty.

## How to keep branches up to date

To update one's local copy of a branch with the latest modifications of that branch on the upstream repository do:
```bash
cd sndsw
git checkout <branch>
git pull --rebase
cd ..
```
and build the software as usual per the [Build instructions](#build-instructions).

While working on your local copy of a feature `branch`, it is possible that the upstream `master` software changes (e.g. because a pull request was merged into master).
Then one propagates the updates of the upstream `master` to the local `branch` (`master -> branch`) doing:
```bash
cd sndsw
git checkout master
git pull --rebase
git checkout <branch>
git pull --rebase # skip this step if the branch only exists locally
git rebase -i master
cd ..
```
This will put all commits of the feature branch on top of the `master` commits.
Note that before the `rebase` the local feature `branch` was updated via `git pull --rebase` too in case it changed on the upstream repository.

If the `master` and the local `branch` both change the same line(s) in a file(s), a `conflict` arises. Don't panic!
Follow the command-line instructions to resolve them or seek help through the [snd-software](mailto:snd-software@cern.ch) mailing list
or the [Software and Analysis Mattermost channel](https://mattermost.web.cern.ch/sndlhc-daq/channels/software-and-analysis).
One can verify the `commit history` reading the `git log` or inspecting via the graphical tool typing `gitk`.

After solving any encountered `conflict`, build the updated branch as per the [Build instructions](#build-instructions).

Following a `rebase` and after solving `conflicts`, to push one's local changes to the feature `branch` on the upstream repository do:
```bash
git push --force-with-lease --set-upstream origin <branch>
```
Follow the link for further reading why we use [`--force-with-lease` flag](https://stackoverflow.com/questions/52823692/git-push-force-with-lease-vs-force/52823955#52823955).

## How to contribute code

Proposals for contributions to any target branch are made using `Pull requests`.
Furthermore, all `Pull requests` to the `master` branch on the upstream repository go through a review process by the `sndsw` [`core-developers`](https://github.com/orgs/SND-LHC/teams/core-developers).
To make a `Pull request`, follow the guidelines below:

1. Prepare you feature `branch` and commit all your updates/fixes.
2. Update the branch and take care of potential conflicts, as described [above](#update-branch-instructions)
3. Go online to [the sndsw Pull request webpage](https://github.com/SND-LHC/sndsw/pulls) and click on `New pull request`.
   Follow through the fields and verify the request goes from `branch` to the desired branch of `SND-LHC/sndsw`, i.e.
   `base:target_branch <- compare:branch`
4. Leave a message explaining your changes, the need for them, etc.
For `Pull requests` to the `master` branch:
5. On the right panel, under the `Reviewers` heading one can chose who should review the code, e.g. the expert for a syb-system or topic, or someone who you have discussed the changes with.
   Otherwise, the default is `core-developers`.
6. Create the `Pull request`.


# Docker Instructions

Docker is **not** the recommended way to run `sndsw` locally. It is ideal
for reproducing reproducible, stateless environments for debugging, HTCondor
and cluster use, or when a strict separation between `sndsw` and the host is
desirable.

1. Build an docker image from the provided `Dockerfile`:
    ```bash
    git clone https://github.com/SND-LHC/sndsw.git
    cd sndsw
    docker build -t sndsw .
    ```
2. Run the `sndsw` docker image:
    ```bash
    docker run -i -t --rm sndsw /bin/bash
    ```
3. Advanced docker run options:
    ```bash
    docker run -i -t --rm \
    -e DISPLAY=unix$DISPLAY -v /tmp/.X11-unix:/tmp/.X11-unix \
    -v /local\_workdir:/image\_workdir \
    sndsw /bin/bash
    ```
    The option `-e DISPLAY=unix$DISPLAY -v /tmp/.X11-unix:/tmp/.X11-unix` forwards graphics from the docker to your local system (similar to `ssh -X`). The option `-v /local_workdir:/image_workdir` mounts `/local_workdir` on the local system as `/image_workdir` within docker.
