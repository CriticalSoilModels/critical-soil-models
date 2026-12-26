# Run by pixi when it activates the environment (see pixi.toml).
# Puts LFortran on the path: the build in LFORTRAN_HOME, or ~/opt/lfortran/current.

lfortran_home="${LFORTRAN_HOME:-$HOME/opt/lfortran/current}"
if [ -x "$lfortran_home/bin/lfortran" ]; then
   export PATH="$lfortran_home/bin:$PATH"
else
   echo "critical-soil-models: no LFortran in $lfortran_home. Set LFORTRAN_HOME, or use: pixi run test-gfortran" >&2
fi
unset lfortran_home

