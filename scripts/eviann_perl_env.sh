#!/usr/bin/env bash

# Source this helper in the EviAnn process only; other LRSDAY modules need CPAN.
configure_eviann_perl() {
    local trnascan_executable=$1 perl_directory trnascan_directory library

    perl_bin=$(command -v -- "${PERL_BIN:-perl}") || {
        echo "Error: PERL_BIN is unavailable: ${PERL_BIN:-perl}" >&2
        return 1
    }
    [[ -x $perl_bin ]] || {
        echo "Error: PERL_BIN is not executable: $perl_bin" >&2
        return 1
    }
    perl_directory=$(cd -- "$(dirname -- "$perl_bin")" && pwd -P) || return 1
    perl_bin="$perl_directory/$(basename -- "$perl_bin")"
    export PERL_BIN="$perl_bin"
    export PATH="$perl_directory:$PATH"

    # CPAN's Encode.so can have a different ABI from the active Perl. These
    # entry points need core modules and tRNAscan-SE's own library directories.
    # PERL5OPT may inject local::lib or -I even after PERL5LIB is replaced.
    unset PERL5OPT PERLLIB
    export PERL5LIB="${EVIANN_PERL5LIB:-}"
    trnascan_directory=$(cd -- "$(dirname -- "$trnascan_executable")" && pwd -P) || return 1
    for library in "$trnascan_directory" "$trnascan_directory/../lib/tRNAscan-SE"; do
        if [[ -d $library ]]; then
            library=$(cd -- "$library" && pwd -P) || return 1
            export PERL5LIB="${PERL5LIB:+$PERL5LIB:}$library"
        fi
    done

    "$perl_bin" -MConfig -MEncode -MGetopt::Long -e \
        'printf "Perl: %s (%s); Encode: %s\n", $^X, $Config{version}, $INC{"Encode.pm"};' || {
        echo "Error: EviAnn Perl preflight failed. Select a working PERL_BIN and check EVIANN_PERL5LIB for incompatible modules; old annotation results were not removed." >&2
        return 1
    }
}
