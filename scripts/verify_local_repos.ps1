param(
    [string]$RepoRoot = (Join-Path (Get-Location) "soybean-biocro-repos")
)

$ErrorActionPreference = "Continue"
$missing = 0
$warnings = 0

function Report-File {
    param([string]$RelativePath)
    $full = Join-Path $RepoRoot $RelativePath
    if (Test-Path -LiteralPath $full -PathType Leaf) {
        Write-Output "[OK]      $RelativePath"
    } else {
        Write-Output "[MISSING] $RelativePath"
        $script:missing++
    }
}

function Report-Directory {
    param([string]$RelativePath, [string]$Label)
    $full = Join-Path $RepoRoot $RelativePath
    if (-not (Test-Path -LiteralPath $full -PathType Container)) {
        Write-Output "[MISSING] $RelativePath ($Label)"
        $script:missing++
        return
    }
    $count = (Get-ChildItem -LiteralPath $full -Recurse -File -Force -ErrorAction SilentlyContinue | Measure-Object).Count
    if ($count -gt 0) {
        Write-Output "[OK]      $RelativePath ($Label, files=$count)"
    } else {
        Write-Output "[EMPTY]   $RelativePath ($Label; ZIP download does not include Git submodule contents)"
        $script:warnings++
    }
}

Write-Output "Repository root: $RepoRoot"
if (-not (Test-Path -LiteralPath $RepoRoot -PathType Container)) {
    Write-Output "[MISSING] Repository root directory"
    exit 1
}

Write-Output "`n== Soybean-BioCro =="
Report-File "Soybean-BioCro\README.md"
Report-File "Soybean-BioCro\Data\SoyFACE_data\2002_ambient_biomass.csv"
Report-File "Soybean-BioCro\Data\Weather_data\2002_Bondville_IL_daylength.csv"
Report-File "Soybean-BioCro\Data\Soybean-BioCro_Parameters\soybean_initial_values.R"
Report-File "Soybean-BioCro\Data\Soybean-BioCro_Parameters\soybean_parameters.R"
Report-File "Soybean-BioCro\Data\Soybean-BioCro_Parameters\soybean_modules.R"
Report-File "Soybean-BioCro\ReproduceFigures\SoybeanBioCro-Figures.R"
Report-File "Soybean-BioCro\ParameterOptimization\multiyear_BioCro_optim.R"
Report-Directory "Soybean-BioCro\biocro" "submodule biocro"

Write-Output "`n== Soybean-Sensitivity =="
Report-File "Soybean-Sensitivity\README.md"
Report-File "Soybean-Sensitivity\Sensitivity_run\running\SoybeanBioCro-Sensitivity.R"
Report-File "Soybean-Sensitivity\Sensitivity_run\running\SoybeanBioCro-Sensitivity_Bootstrap.R"
Report-File "Soybean-Sensitivity\Sensitivity_run\plotting\run_fig1.R"
Report-File "Soybean-Sensitivity\Sensitivity_run\plotting\run_fig4.R"
Report-File "Soybean-Sensitivity\Weather_data\2006_Bondville_IL_daylength.csv"
Report-File "Soybean-Sensitivity\Sensitivity_run\results_rds\results_CO2_400_stage0_05_withLAI_maxpod_new.rds"
Report-Directory "Soybean-Sensitivity\biocro" "submodule biocro"

Write-Output "`n== BioCro-ePhotosynthesis =="
Report-File "BioCro-ePhotosynthesis\README.md"
Report-File "BioCro-ePhotosynthesis\run_biocro_ephoto.R"
Report-File "BioCro-ePhotosynthesis\weather_data\NASA_data\BioCroInputs\site_1_2010_2022.csv"
Report-File "BioCro-ePhotosynthesis\Reproduce_Figs_isP\plotting_barplot.R"
Report-File "BioCro-ePhotosynthesis\Reproduce_Figs_isP\BioCro_standalone_CO2_400ppm.rds"
Report-Directory "BioCro-ePhotosynthesis\Reproduce_Figs_isP\results_r2_V2V13_sf1_2006" "precomputed sf1 2006"
Report-Directory "BioCro-ePhotosynthesis\Reproduce_Figs_isP\results_r2_V2V13_sf2_2006" "precomputed sf2 2006"
Report-Directory "BioCro-ePhotosynthesis\models\ePhotosynthesis_C" "submodule ePhotosynthesis_C"
Report-Directory "BioCro-ePhotosynthesis\models\BML-ePhotosynthesis" "submodule BML-ePhotosynthesis"

Write-Output "`n== Known script references that may be absent =="
foreach ($rel in @(
    "BioCro-ePhotosynthesis\weather_data\2006_Bondville_IL_daylength.csv",
    "BioCro-ePhotosynthesis\Reproduce_Figs_isP\BioCro_standalone_doy240.rds"
)) {
    $full = Join-Path $RepoRoot $rel
    if (Test-Path -LiteralPath $full -PathType Leaf) {
        Write-Output "[OK]      $rel"
    } else {
        Write-Output "[WARN]    $rel is referenced by an official script but absent locally; verify with GitHub or supply an official input before running."
        $script:warnings++
    }
}

Write-Output "`n== Runtime commands =="
foreach ($cmd in @("Rscript.exe", "R.exe")) {
    $found = Get-Command $cmd -CommandType Application -ErrorAction SilentlyContinue
    if ($found) {
        Write-Output "[OK]      $cmd -> $($found.Source)"
    } else {
        Write-Output "[WARN]    $cmd not found in PATH; simulation scripts cannot be executed without R."
        $script:warnings++
    }
}

Write-Output "`nSummary: missing=$missing warning=$warnings"
if ($missing -gt 0) { exit 1 }
exit 0
