$ErrorActionPreference='Stop'
Add-Type -Path (Join-Path $PSScriptRoot 'Recount.cs') -CompilerOptions '/checked+','/optimize+'
foreach ($pair in @(@(11,67),@(4,11),@(4,67))) {
    $instance = [Recount]::new($pair[0],$pair[1])
    $instance.write($PSScriptRoot)
}
