# Fiduwave build helper for Windows (windows-gnu toolchain).
#
# Usage:  .\build.ps1 [cargo arguments...]        e.g.  .\build.ps1 build --release
#         .\build.ps1 test --workspace
#
# It puts a modern MinGW-w64 binutils directory first on PATH (an old Dev-C++ toolchain on this
# machine shadows `dlltool`/`as`, which breaks the `windows-sys` crate), then runs cargo.
param([Parameter(ValueFromRemainingArguments = $true)] [string[]] $CargoArgs)

$candidates = @(
    "$env:LOCALAPPDATA\Microsoft\WinGet\Packages\BrechtSanders.WinLibs.POSIX.MSVCRT_Microsoft.Winget.Source_8wekyb3d8bbwe\mingw64\bin",
    "C:\mingw64\bin",
    "C:\msys64\mingw64\bin"
)
foreach ($c in $candidates) {
    if (Test-Path (Join-Path $c "dlltool.exe")) {
        $env:PATH = "$c;$env:PATH"
        break
    }
}
if (-not $CargoArgs) { $CargoArgs = @("build", "--release") }
Set-Location $PSScriptRoot
& cargo @CargoArgs
exit $LASTEXITCODE
