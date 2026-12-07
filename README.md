# Integer Programming Framework (LILP) for RNA 2D structure prediction.

Model performance is verified on Archive II dataset of sequences and structures, and compared to three DP methods RNAstructure, RNAfold and UNAfold.

# Installation guide for WSL VSCode

install Python 3.12 on WSL

install WSL extension for VScode

open working directory in WSL:UBUNTU in VSCode

install Gurobi with academic license

## ENVIRONMENT SETUP

`python3 -m venv path/to/venv/`

`source path/to/venv/bin/activate`

`pip install --upgrade pip`

`pip install -r requirements.txt`

Set correct python interpreter: Ctrl+Shift+P -> Python: Select Interpreter -> Enter interpreter path: path/to/venv/bin/python3.12

## PREREQUISITES

extract archiveii.tar to the code parent directory 

### RNAstructure 

install RNAstructure from tarball

add the path

`echo 'export PATH=$HOME/path/to/RNAstructure/exe:$PATH' >> ~/.bashrc`
`echo 'export DATAPATH=$HOME/path/to/RNAstructure/data_tables' >> ~/.profile`

### ViennaRNA (RNAfold)

`sudo apt update`

`sudo apt install -y build-essential libgsl-dev python3-dev swig python3-pip pkg-config`

`wget https://www.tbi.univie.ac.at/RNA/download/sourcecode/2_7_x/ViennaRNA-2.7.2.tar.gz`

`tar -xvzf ViennaRNA-2.7.2.tar.gz`

`cd ViennaRNA-2.7.2`

`./configure --prefix=$HOME/path/to/ViennaRNA`

`make`

`make check`

`make install`

`echo 'export PATH="$HOME/path/to/ViennaRNA/bin:$PATH"' >> ~/.bashrc`

`echo 'export LD_LIBRARY_PATH="$HOME/path/to/ViennaRNA/lib:$LD_LIBRARY_PATH"' >> ~/.bashrc`

### UNAfold

`install unafold from tarball`

`export PATH="$HOME/path/to/unafold/bin:$PATH"`

### Install packages

`python -m pip install -e .`

## CODE RUN
1. Set the range of lengths of the sequences to test: `len_start`, `len_end` in constants_paths.py,
   or the environment variables `LILP_LEN_START`, `LILP_LEN_END`, which override the file. For example:

    `LILP_LEN_START=0 LILP_LEN_END=50`

2. Run prepro_run.py to initialize all folder names, paths and to prepare files for testing and references in correct format.

3. Set the range of sequences to test: `n1`, `n2` in store_results.py, or `LILP_N1`, `LILP_N2`.
   For example, the first sequence of the list:

    `LILP_N1=0 LILP_N2=1`

    Other settings from the environment:

    | variable | default | meaning |
    | --- | --- | --- |
    | `LILP_TIME_LIMIT` | 7200 | time limit in seconds |
    | `LILP_THREADS` | 24 | Gurobi threads |
    | `LILP_MODEL_NAME` | `cb-xyz` | name of the run, used in the results file name |
    | `LILP_SAMPLE`, `LILP_SAMPLE_SIZE` | none, 100 | only the sequences of a sample (TSV with columns `name`, `order`) with `order` < size |
    | `LILP_WRITE_LP`, `LILP_WRITE_INCUMBENTS` | 1, 1 | 0: no .lp file and no incumbent .sol files (large for long sequences) |

    Sequences that already have a row in the results file are skipped, so an interrupted run can be
    started again. A sequence without a solution within the time limit gets a row with NaN.

4. Run store_results.py to solve the LILP model and store the results in *ilp_results.txt*

## DIRECTORIES ORGANIZING 

**constant_paths.py**

names and paths to directories for storing reference structures, DP generated structures, LILP optimization solutions and logs:

*arch_rel_path* -- path to archiveii directory

*badfiles_dir* -- folder to store .seq files that do not have corresponding .ct structures, not useful for testing

*seq_len_dir*  -- directory to store sequences of size less or equal to {seq_len}

*ct_len_dir*  -- directory to store structures of sequences of size less or equal to {seq_len}

*lp_folder_name* -- folder to store models as .lp files

*sol_folder_name* --  folder to store solutions .sol files

*dot_bracket_folder_name* -- folder to store solutions in dot-bracket format

*dot_bracket_archive_folder_name* -- folder to store archive reference structures in dot-bracket format

*rnastructure_folder_name* -- folder to store structures .ct files ganerated by RNAstructure algorithm

*dot_bracket_rnastructure_folder_name* -- folder to store RNAstructure structures in dot-bracket format

*efn2_archive_folder_name* -- folder with .txt files with energies calculated with RNAstructure software for archive reference structures

*rnastruct_path* -- path to "RNAstructure6.5/exe" execution files

## DATA PREPROCESSING 

**prepro_run.py**

executes several commands to prepare reference structures to test loop-decomposition milp model 

**prepro_utils.py**

functions to preprocess .seq and .ct files, create folders and writing results to files

## WARM START

**LILP/warmstart/**

A start structure, from a simplified LILP model or from another program, is given to Gurobi as a
MIP start of the full model. Set by the environment:

| variable | values | meaning |
| --- | --- | --- |
| `LILP_START` | `none` (default), `lilp_init`, `file` | source of the start structure |
| `LILP_T_INIT` | seconds | `lilp_init`: time limit of the simplified model (stem, hairpin, internal and bulge loops, no multiloop variables) |
| `LILP_START_FILE` | path | `file`: TSV with columns `name`, `structure` (dot-bracket), `seconds` (time of the prediction) |
| `LILP_START_FALLBACK` | `partial` (default), `none` | a start that breaks a constraint of the full model: only its pairs (Gurobi completes the rest) or no start |
| `LILP_WRITE_START_SOL` | `1` (default), `0` | write the complete start as a .sol file |

`LILP_START=lilp_init LILP_T_INIT=180 LILP_TIME_LIMIT=7200 python -m LILP.store_results`

1. Pairs without a variable in LILP (non-canonical, closing fewer than 3 nucleotides) are removed;
   pseudoknot brackets are left out.
2. `full_start.py` maps the structure to every variable of the full model (P, STEM, HAIRPIN,
   INTERNAL, BULGE, BRANCH, BP, CBRANCH, X/Y/Z, SSQ) and checks all constraints. Helices that
   would be branches closing fewer than 7 nucleotides are removed.
3. A start without violated constraints is set as a complete start, otherwise
   `LILP_START_FALLBACK` decides.
4. Common time budget: the time limit of the full model is `LILP_TIME_LIMIT` minus the time of the
   start (prediction or simplified model, and the mapping).

Statistics of every start (source, removed pairs, violated constraints, objective of the start,
first solution, ...) go to `results/WS_<len_start>_<len_end>_<model>.tsv`.

## TESTS

`PYTHONPATH=.:LILP pytest test/`

`test_warmstart.py` and `test_andronescu_tables.py` need no Gurobi licence; `test_full_start.py`
and `test_parameter_switch.py` build Gurobi models.
