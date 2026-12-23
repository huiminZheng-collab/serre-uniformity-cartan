$ErrorActionPreference='Stop'
Add-Type -AssemblyName System.Numerics
Add-Type -Path (Join-Path $PSScriptRoot 'Horizontal79.cs') -ReferencedAssemblies System.Numerics
Add-Type -Path (Join-Path $PSScriptRoot 'Even79.cs') -ReferencedAssemblies System.Numerics
foreach ($pair in @(@(4,11),@(4,67))) {
    $label="h$($pair[0])_$($pair[1])"; $file=Join-Path $PSScriptRoot "$label.out"
    $engine=[Even79]::new($pair[0],$pair[1]); $engine.Run($file)
    Write-Output "$label completed"
}
$label='h11_67'; $file=Join-Path $PSScriptRoot "$label.out"
$engine=[Horizontal79]::new(11,67); $engine.Run($file)
Write-Output "$label completed"
