#!/bin/bash
# Double-click in Finder to start the tool (opens your browser). Close the Terminal window to stop it.
cd "$(dirname "$0")" && exec python3 serve.py
