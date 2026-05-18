@echo off
setlocal

echo ==========================================
echo  Setting up Miniconda and xTB for Windows
echo ==========================================

REM Check if conda is already installed (checking common locations)
if exist "%USERPROFILE%\miniconda3\Scripts\conda.exe" goto skip_install
if exist "%USERPROFILE%\anaconda3\Scripts\conda.exe" goto skip_install

echo Downloading Miniconda for Windows...
curl -o miniconda.exe https://repo.anaconda.com/miniconda/Miniconda3-latest-Windows-x86_64.exe

echo Installing Miniconda silently (this may take a minute)...
start /wait "" miniconda.exe /InstallationType=JustMe /RegisterPython=0 /S /D=%USERPROFILE%\miniconda3
del miniconda.exe

:skip_install
echo Activating Conda...
if exist "%USERPROFILE%\miniconda3\Scripts\activate.bat" (
    call "%USERPROFILE%\miniconda3\Scripts\activate.bat"
) else if exist "%USERPROFILE%\anaconda3\Scripts\activate.bat" (
    call "%USERPROFILE%\anaconda3\Scripts\activate.bat"
) else (
    echo Conda not found in expected locations. Please install manually.
    pause
    exit /b 1
)

echo Installing xTB via conda-forge...
call conda install -c conda-forge xtb -y

echo Installing Python dependencies...
if exist requirements.txt (
    call pip install -r requirements.txt
) else (
    echo requirements.txt not found! Please run this script in the same folder as requirements.txt
)

echo ==========================================
echo Installation complete!
echo You can now run your xtb_conformer_cache_builder_local.py script.
echo In the future, you can open "Anaconda Prompt" from your Start Menu to access Conda.
echo ==========================================
pause
