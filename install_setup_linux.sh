#!/bin/bash
set -e

echo "=========================================="
echo " Setting up Miniconda and xTB for Linux"
echo "=========================================="

# Check if conda is already installed
if command -v conda &> /dev/null; then
    echo "Conda is already installed."
else
    echo "Downloading Miniconda for Linux..."
    wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh -O miniconda.sh

    echo "Installing Miniconda silently..."
    bash miniconda.sh -b -p $HOME/miniconda3
    rm miniconda.sh
    
    # Initialize conda for the current shell session
    source $HOME/miniconda3/bin/activate
fi

echo "Installing xTB via conda-forge..."
conda install -c conda-forge xtb -y

echo "Installing Python dependencies..."
pip install -r requirements.txt

echo "=========================================="
echo "Installation complete!"
echo "If this is a fresh Conda install, you may need to run:"
echo "source ~/miniconda3/bin/activate"
echo "=========================================="
