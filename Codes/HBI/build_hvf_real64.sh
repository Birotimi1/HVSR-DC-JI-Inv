#!/bin/sh
# Build the external HV-DFA v1.5 source for the HBI MATLAB wrappers.
# $1 contains HV.f90 and its includes. $2 is the HBI_HVF_BIN directory.
set -eu
if [ "$#" -ne 2 ] || [ ! -f "$1/HV.f90" ]; then
    echo "Usage: $0 <HV-DFA source directory> <output bin directory>" >&2
    exit 2
fi
src=$(cd "$1" && pwd -P)
mkdir -p "$2"
bin=$(cd "$2" && pwd -P)
work=$(mktemp -d "$bin/.hvf-build.XXXXXXXX")
trap 'rm -rf "$work"' EXIT
trap 'exit 1' HUP INT TERM
cd "$work"

# Promote default REAL and its literals while keeping DOUBLE PRECISION at
# 64 bits. Using only -fdefault-real-8 can promote DOUBLE to 128 bits.
fc=${FC:-gfortran}
set -- -O3 -ffree-line-length-none -fdefault-real-8 -fdefault-double-8
cat > check.f90 <<'EOF'
program check
  if (storage_size(1.0) /= 64 .or. storage_size(1.d0) /= 64) error stop 1
end program check
EOF
"$fc" "$@" check.f90 -o check
./check
"$fc" "$@" -J "$work" -I "$src" "$src/HV.f90" -o HVf_real64

# Bind the build record to this exact executable. Leave the old HVf alone.
if command -v sha256sum >/dev/null 2>&1; then
    sha256sum HVf_real64 > HVf_real64.sha256
else
    shasum -a 256 HVf_real64 > HVf_real64.sha256
fi
mv HVf_real64 HVf_real64.sha256 "$bin/"
printf 'Built %s/HVf_real64\nSet HBI_HVF_BIN to %s\n' "$bin" "$bin"
