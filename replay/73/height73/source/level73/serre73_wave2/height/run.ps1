$ErrorActionPreference='Stop'
Add-Type -Path (Join-Path $PSScriptRoot 'Horizontal73.cs')
foreach ($pair in @(@(43,31),@(43,83),@(31,83))) {
    $label = "h$($pair[0])_$($pair[1])"
    $file = Join-Path $PSScriptRoot "$label.out"
    $engine = [Horizontal73]::new($pair[0],$pair[1])
    if (Test-Path -LiteralPath $file) {
        $copy = Join-Path $PSScriptRoot "$label.check"
        $engine.Run($copy)
        if ((Get-FileHash -LiteralPath $file).Hash -ne (Get-FileHash -LiteralPath $copy).Hash) {throw "Mismatch $label"}
    } else {$engine.Run($file)}
    Write-Output "$label completed"
}
