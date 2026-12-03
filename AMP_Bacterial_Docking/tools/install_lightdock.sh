#!/bin/sh
# Runs only inside the dedicated AMP_Docking_Ubuntu_2204 distribution.
set -eu
export DEBIAN_FRONTEND=noninteractive
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
apt-get update
apt-get install -y python3 python3-dev python3-pip python3-venv build-essential libxml2-dev libjson-c-dev pkg-config ca-certificates
python3 -m venv /opt/ampdock-lightdock
/opt/ampdock-lightdock/bin/python -m pip install 'pip<26' wheel 'setuptools<81'
/opt/ampdock-lightdock/bin/python -m pip install 'numpy==1.26.4' 'Cython<3' 'scipy<1.14'
/opt/ampdock-lightdock/bin/python -m pip install 'prody>=2.0.1,<3' 'freesasa>=2.0.3,<3'
/opt/ampdock-lightdock/bin/python -m pip install --no-build-isolation 'lightdock==0.9.4'
/opt/ampdock-lightdock/bin/python -m pip check
/opt/ampdock-lightdock/bin/python -m pip freeze
/opt/ampdock-lightdock/bin/lightdock3_setup.py --help
/opt/ampdock-lightdock/bin/lightdock3.py --help
/opt/ampdock-lightdock/bin/lgd_generate_conformations.py --help
if ! id ampdock >/dev/null 2>&1; then
    useradd --system --create-home --home-dir /home/ampdock --shell /usr/sbin/nologin ampdock
fi
