$ErrorActionPreference = 'Stop'
Set-Location (Split-Path $PSScriptRoot -Parent)
$env:UV_PYTHON_INSTALL_DIR = "$PWD\.python"
$env:UV_PYTHON_BIN_DIR = "$PWD\.tools\python-bin"
$env:UV_CACHE_DIR = "$PWD\.tools\cache"
$env:UV_PYTHON_INSTALL_REGISTRY = '0'
if (-not (Test-Path .tools\uv\uv.exe)) {
    New-Item -ItemType Directory -Force .tools | Out-Null
    Invoke-WebRequest 'https://github.com/astral-sh/uv/releases/download/0.13.13/uv-x86_64-pc-windows-msvc.zip' -OutFile .tools\uv.zip
    Expand-Archive -LiteralPath .tools\uv.zip -DestinationPath .tools\uv -Force
}
if (-not (Test-Path .venv\Scripts\python.exe)) {
    & .\.tools\uv\uv.exe python install 3.12.16 --no-registry
    if ($LASTEXITCODE) { throw 'Python installation failed' }
    & .\.tools\uv\uv.exe venv --python 3.12.16 --seed .venv
    if ($LASTEXITCODE) { throw 'Virtual environment creation failed' }
}
$dependencyFile = if (Test-Path requirements-lock.txt) { 'requirements-lock.txt' } else { 'requirements.txt' }
& .\.tools\uv\uv.exe pip install --python .venv\Scripts\python.exe -r $dependencyFile
if ($LASTEXITCODE) { throw 'Dependency installation failed' }
& .\.tools\uv\uv.exe pip install --python .venv\Scripts\python.exe --no-deps -e .
if ($LASTEXITCODE) { throw 'Package installation failed' }
& .\.venv\Scripts\python.exe scripts\bootstrap.py
if ($LASTEXITCODE) { throw 'Database initialization failed' }
& .\.venv\Scripts\python.exe -m pip check
if ($LASTEXITCODE) { throw 'Dependency validation failed' }
Write-Output 'Installation completed. Run scripts\start.bat'
