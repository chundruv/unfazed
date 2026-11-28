#!/bin/bash

set -exo pipefail

WORKSPACE=$(pwd)

echo "export PATH=$WORKSPACE/anaconda/bin:$PATH" >> "${BASH_ENV:-/dev/null}"
export PATH="$WORKSPACE/anaconda/bin:$PATH"

pythonversion="${1:-3}"
if [[ "$pythonversion" != "3" ]]; then
    echo -e "\nERROR: Python 3 designation required. Supplied: $pythonversion\n"
    exit 1
fi

if [[ ! -d "$WORKSPACE/anaconda" ]]; then
    mkdir -p "$WORKSPACE"

    if [[ "$OSTYPE" == darwin* ]]; then
        os_tag="MacOSX"
    elif [[ "$OSTYPE" == linux* ]]; then
        os_tag="Linux"
    else
        echo "Unsupported OS: $OSTYPE"
        exit 1
    fi

    arch_tag=$(uname -m)
    if [[ "$arch_tag" == "aarch64" ]]; then
        arch_tag="aarch64"
    elif [[ "$arch_tag" == "arm64" ]]; then
        arch_tag="arm64"
    else
        arch_tag="x86_64"
    fi

    installer="Miniconda3-latest-${os_tag}-${arch_tag}.sh"
    curl -fsSLO "https://repo.anaconda.com/miniconda/${installer}"
    bash "${installer}" -b -p "$WORKSPACE/anaconda"
    rm -f "${installer}"

    # conda-forge only: --override-channels keeps the Anaconda `defaults` channel
    # (Terms-of-Service prompt in non-interactive runs) out of the solve. No
    # bcftools/htslib here: they live on bioconda, and the harness uses pysam's
    # bundled htslib (make_synthetic_cohort falls back to pysam.bcftools).
    conda install -y --override-channels -c conda-forge python=3.12 wget
    pip install --upgrade pip setuptools wheel
    pip install -r requirements-dev.txt
fi
