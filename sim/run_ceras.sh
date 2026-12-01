#!/bin/bash
# Fly the CeRAS CSR-01 (A320-class) at cruise in the rc-jet sim
cd "$(dirname "$0")"
ELODIN_BDX_PACKAGE=model/ceras_package \
ELODIN_RC_JET_ALTITUDE_M=10668 \
ELODIN_RC_JET_SPEED_MPS=230 \
ELODIN_ASSETS_DIR=~/elodin-src/assets \
ELODIN_RC_JET_NO_CONTROLLER=1 \
elodin run main.py
