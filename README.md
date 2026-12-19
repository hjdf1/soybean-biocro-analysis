# soybean-biocro-analysis

Codex skill for analyzing soybean photosynthesis, growth, dry-matter partitioning, and yield with the official repositories:

- [cropsinsilico/Soybean-BioCro](https://github.com/cropsinsilico/Soybean-BioCro)
- [cropsinsilico/Soybean-Sensitivity](https://github.com/cropsinsilico/Soybean-Sensitivity)
- [Matthews-Research-Group/BioCro-ePhotosynthesis](https://github.com/Matthews-Research-Group/BioCro-ePhotosynthesis)

This repository contains only the analysis skill and its supporting references/scripts. It does not bundle the upstream repositories.

## Install as a personal Codex skill

Clone this repository into your personal skills directory as `soybean-biocro-analysis`:

```bash
git clone https://github.com/hjdf1/soybean-biocro-analysis.git ~/.codex/skills/soybean-biocro-analysis
```

On Windows PowerShell, the target directory is typically `%USERPROFILE%\.codex\skills\soybean-biocro-analysis`.

## Usage

Invoke the skill explicitly:

```text
$soybean-biocro-analysis
```

Before running an analysis, place or clone the official repositories under `<project>/soybean-biocro-repos` and run the verification helper:

```powershell
powershell.exe -NoProfile -ExecutionPolicy Bypass -File scripts\verify_local_repos.ps1 -RepoRoot <path-to-soybean-biocro-repos>
```

The skill covers data preprocessing, exploratory analysis, official model/sensitivity workflow reuse, publication-ready visualization, and evidence-based conclusions. It requires verification of local files and uses web GitHub when a file is missing or upstream documentation differs.
