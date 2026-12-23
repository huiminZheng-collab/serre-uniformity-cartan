$ErrorActionPreference='Stop'
Add-Type -Path (Join-Path $PSScriptRoot 'LocalProducts73.cs') -CompilerOptions '/optimize'
foreach ($pair in @(@(43,31),@(43,83),@(31,83))) {
    $f = Join-Path $PSScriptRoot "../../serre73_wave2/height/h$($pair[0])_$($pair[1]).out"
    [LocalProducts73]::Verify($f,$pair[0],$pair[1])
}
