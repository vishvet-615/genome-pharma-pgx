# Stargazer setup

Stargazer is an optional external star-allele caller used only for comparison with the internal TSV-driven caller.

The main GeNOME Pharma pipeline runs without Stargazer.

## License and download

Stargazer is not included in this repository. Its University of Washington license permits non-profit academic research use but explicitly prohibits distribution of the software.

Each user must obtain Stargazer from the official website and accept its terms:

https://stargazer.gs.washington.edu/stargazerweb/res/form.html

Keep the downloaded distribution outside this Git repository, for example:

```text
workspace/
|-- genome-pharma-pgx/
`-- genome-pharma-runtime/
    `-- tools/
        `-- stargazer/
            `-- stargazer/
```

The path passed to `--stargazer_bin` must point to the runnable Stargazer package or executable expected by the local installation.

## Why WSL is recommended on Windows

Stargazer depends on scientific and bioinformatics libraries including `pysam`. Native Windows installation may require compilation and can fail when a compatible wheel is unavailable.

WSL/Ubuntu provides a more predictable runtime:

```bash
sudo apt update
sudo apt install -y python3-pysam python3-numpy python3-pandas python3-scipy python3-matplotlib
```

Test the separately downloaded installation:

```bash
python3 /mnt/c/path/to/genome-pharma-runtime/tools/stargazer/stargazer -h
python3 /mnt/c/path/to/genome-pharma-runtime/tools/stargazer/stargazer -v
```

## Direct VCF-only test in WSL

```bash
python3 /mnt/c/path/to/genome-pharma-runtime/tools/stargazer/stargazer \
  -a grc38 \
  -d wgs \
  -t cyp3a5 \
  -i /mnt/c/path/to/genome-pharma-runtime/data/input.vcf.gz \
  -o /mnt/c/path/to/genome-pharma-runtime/results/stargazer_cyp3a5
```

Use the genome-build value that matches both the input coordinates and the selected Stargazer release. In the development dataset, `grc38` produced marker overlap while `hg19` did not.

## Running through the GeNOME Pharma wrapper

After installing this project with `pip install -e .`:

```powershell
$runtime = Resolve-Path ..\genome-pharma-runtime
$stargazer = "$runtime\tools\stargazer\stargazer"

.\.venv\Scripts\genome-pharma-pgx.exe `
  --vcf "$runtime\data\input.vcf.gz" `
  --config_dir .\config `
  --out_dir "$runtime\results\stargazer_crosscheck" `
  --run_stargazer `
  --stargazer_use_wsl `
  --stargazer_bin $stargazer `
  --stargazer_genome_build grc38 `
  --stargazer_data_type wgs `
  --stargazer_genes CYP3A5,CYP2C19,CYP2C9,CYP2B6,SLCO1B1
```

The wrapper runs Stargazer once per selected gene and creates:

```text
stargazer_comparison.tsv
stargazer/<GENE>/
```

## Comparison statuses

- `MATCH` - both callers produced the same normalized diplotype;
- `MISMATCH` - both produced calls, but the diplotypes differ;
- `OUR_ONLY` - only the internal caller produced a result;
- `STARGAZER_ONLY` - only Stargazer produced a result;
- `STARGAZER_NO_CALL` - Stargazer reported no genotype;
- `NOT_RUN` - Stargazer could not be executed;
- `NO_CALL` - neither side yielded a usable call.

## Interpretation limits

Stargazer should be treated as an external cross-check, not as absolute truth.

VCF-only mode may not fully evaluate:

- copy-number variation;
- gene deletions or duplications;
- hybrid genes;
- structural variants;
- read-depth evidence.

For complex genes such as `CYP2D6`, follow the Stargazer documentation and provide BAM/CRAM, GDF, control-gene, or other required inputs.
