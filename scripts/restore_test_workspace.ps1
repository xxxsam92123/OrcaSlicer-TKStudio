$ErrorActionPreference = 'Stop'

# CTest discovery files and test binaries both embed paths from the build job.
# Hosted Windows runners can use different drive letters for the same checkout.
$current = (Get-Location).ProviderPath
$original = (Get-Content -LiteralPath test-build-workspace.txt -Raw).Trim()
$original = $original.Replace('/', '\')
if ($original -eq $current) { return }

if ($original -notmatch '^[A-Za-z]:\\' -or $original.Substring(2) -ne $current.Substring(2)) {
    throw "Test bundle workspace '$original' does not match '$current' apart from the drive letter."
}
if (-not (Test-Path -LiteralPath $original.Substring(0, 3) -PathType Container)) {
    throw "The build workspace drive for '$original' is unavailable."
}
if (Test-Path -LiteralPath $original) {
    throw "The build workspace '$original' already exists."
}

[IO.Directory]::CreateDirectory([IO.Path]::GetDirectoryName($original)) | Out-Null
New-Item -ItemType Junction -Path $original -Target $current | Out-Null
Write-Host "Linked build workspace '$original' to '$current'."