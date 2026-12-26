# Makes slot-in-a-wall.pdf from slot-in-a-wall.md with pandoc and Microsoft Edge.
$ErrorActionPreference = 'Stop'
$here = $PSScriptRoot
$html = Join-Path $here 'slot-in-a-wall.html'
$pdf = Join-Path $here 'slot-in-a-wall.pdf'
Push-Location $here
try {
    pandoc slot-in-a-wall.md -f markdown+tex_math_dollars-implicit_figures -t html5 -s --mathml --embed-resources --css style.css --metadata pagetitle="How much heat passes a slot in a wall?" --metadata lang=en -o $html
    $edge = @("${env:ProgramFiles(x86)}\Microsoft\Edge\Application\msedge.exe", "$env:ProgramFiles\Microsoft\Edge\Application\msedge.exe") |
        Where-Object { Test-Path $_ } | Select-Object -First 1
    $userData = Join-Path ([IO.Path]::GetTempPath()) "edge-pdf-$PID"
    Start-Process $edge -Wait -ArgumentList '--headless', '--disable-gpu', '--no-pdf-header-footer', "--user-data-dir=`"$userData`"",
        "--print-to-pdf=`"$pdf`"", "`"$html`""
} finally {
    Pop-Location
}
Remove-Item $html
Get-Item $pdf | Select-Object Name, Length
