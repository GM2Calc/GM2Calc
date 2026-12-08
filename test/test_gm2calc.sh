#!/bin/sh

BASEDIR="$(dirname $0)"
GM2CALC=${GM2CALC:-bin/gm2calc.x}

if test ! -x "${GM2CALC}"; then
    echo "Warning: GM2Calc not executable: \"${GM2CALC}\"; skipping test"
    exit
fi

errors=0
passes=0

expect_failure() {
    if [ $1 -eq 0 ] ; then
        printf "%s\n" " [FAIL]"
        errors=$(expr $errors + 1)
    else
        printf "%s\n" " [OK]"
        passes=$(expr $passes + 1)
    fi
}

expect_success() {
    if [ $1 -eq 0 ] ; then
        printf "%s\n" " [OK]"
        passes=$(expr $passes + 1)
    else
        printf "%s\n" " [FAIL]"
        errors=$(expr $errors + 1)
    fi
}

test_version_output() {
    printf "%s" "test_version_output"
    ${GM2CALC} "--version" >/dev/null 2>&1
    expect_success "$?"
}

test_help_output() {
    printf "%s" "test_help_output"
    ${GM2CALC} "--help" >/dev/null 2>&1
    expect_success "$?"
}

test_no_input_source() {
    printf "%s" "test_no_input_source $1"
    ${GM2CALC} "--$1-input-file=" >/dev/null 2>&1
    expect_failure "$?"
}

test_detailed_output() {
    printf "%s" "test_detailed_output"
    { cat $2
      cat <<EOF
Block GM2CalcConfig
     0     1     # detailed output
EOF
    } | ${GM2CALC} "--$1-input-file=-" >/dev/null 2>&1
    expect_success "$?"
}

test_gm2calc_output() {
    printf "%s" "test_gm2calc_output"
    { cat $2
      cat <<EOF
Block GM2CalcConfig
     0     4     # GM2CalcOutput
EOF
    } | ${GM2CALC} "--$1-input-file=-" >/dev/null 2>&1
    expect_success "$?"
}

test_spheno_output() {
    printf "%s" "test_spheno_output"
    { cat $2
      cat <<EOF
Block GM2CalcConfig
     0     3     # SPhenoLowEnergy
EOF
    } | ${GM2CALC} "--$1-input-file=-" >/dev/null 2>&1
    expect_success "$?"
}

test_nmssmtools_output() {
    printf "%s" "test_nmssmtools_output"
    { cat $2
      cat <<EOF
Block GM2CalcConfig
     0     2     # SPhenoLowEnergy
EOF
    } | ${GM2CALC} "--$1-input-file=-" >/dev/null 2>&1
    expect_success "$?"
}

# expect exit code $1 and output (stdout and stderr) matching the
# extended regular expression $2 when running the remaining arguments
expect_output() {
    _code="$1"; _pattern="$2"; shift 2
    _out=$("$@" 2>&1)
    _status=$?
    if [ ${_status} -eq ${_code} ] && printf "%s" "${_out}" | grep -qE -- "${_pattern}" ; then
        printf "%s\n" " [OK]"
        passes=$(expr $passes + 1)
    else
        printf "%s\n" " [FAIL] (exit code ${_status}, expected ${_code}; pattern: ${_pattern})"
        errors=$(expr $errors + 1)
    fi
}

# runs GM2Calc with input file $2 of type $1, where the GM2CalcConfig
# block is replaced by the entries in $3
run_with_config() {
    { awk '/^[Bb]lock/ { skip = ($2 == "GM2CalcConfig") } !skip' "$2"
      printf "Block GM2CalcConfig\n%b" "$3"
    } | ${GM2CALC} "--$1-input-file=-"
}

test_unrecognized_option() {
    printf "%s" "test_unrecognized_option"
    expect_output 1 "Unrecognized command line option" ${GM2CALC} --unknown-option
}

test_input_from_file() {
    printf "%s" "test_input_from_file $1"
    expect_output 0 "" ${GM2CALC} "--$1-input-file=$2"
}

test_missing_input_file() {
    printf "%s" "test_missing_input_file"
    expect_output 1 "cannot read input file" ${GM2CALC} "--gm2calc-input-file=${BASEDIR}/non-existent-file.in"
}

test_uncertainty() {
    printf "%s" "test_uncertainty $1 loop order $3"
    expect_output 0 "uncertainty" run_with_config "$1" "$2" " 0 4\n 1 $3\n 5 1\n"
}

test_no_tan_beta_resummation() {
    printf "%s" "test_no_tan_beta_resummation $1"
    expect_output 0 "" run_with_config "$1" "$2" " 0 0\n 1 2\n 2 0\n"
}

test_verbose_output() {
    printf "%s" "test_verbose_output $1"
    expect_output 0 "" run_with_config "$1" "$2" " 4 1\n"
}

test_invalid_config() {
    printf "%s" "test_invalid_config $4"
    expect_output 1 "$4" run_with_config "$1" "$2" "$3"
}

# $3: block name, $4: optional block header suffix (e.g. scale)
test_unrecognized_entry() {
    printf "%s" "test_unrecognized_entry $3"
    expect_output 0 "Unrecognized entry in block $3: 99" \
        sh -c "{ cat '$2'; printf 'Block $3 $4\n 99 1\n'; } | ${GM2CALC} --$1-input-file=-"
}

test_non_numeric_input() {
    printf "%s" "test_non_numeric_input"
    expect_output 1 "non-numeric input" \
        sh -c "{ cat '$1'; printf 'Block GM2CalcInput\n 3 abc\n'; } | ${GM2CALC} --gm2calc-input-file=-"
}

test_missing_hmix_scale() {
    printf "%s" "test_missing_hmix_scale"
    expect_output 1 "Could not determine renormalization scale" \
        sh -c "sed 's/^Block HMIX Q=.*/Block HMIX/' '$1' | ${GM2CALC} --slha-input-file=-"
}

# error message in the SPINFO block (NMSSMTools output format)
test_error_in_spinfo() {
    printf "%s" "test_error_in_spinfo"
    expect_output 1 "4 +Bino mass M1 is zero" run_with_config gm2calc "$1" " 0 2\n 3 0\n"
}

# warning in the SPINFO block: the smuon pole masses (450 and 705 GeV)
# are inconsistent with the muon sneutrino pole mass (519 GeV), which
# fixes the mass of the left-like smuon to 525 GeV
test_warning_in_spinfo() {
    printf "%s" "test_warning_in_spinfo"
    expect_output 0 "3 +Warning: mass of left-like smuon" \
        sh -c "sed -e 's/^\( *1000013  *\)[^ ][^ ]*/\1 4.50000000E+02/' \
                   -e 's/^\( *2000013  *\)[^ ][^ ]*/\1 7.05000000E+02/' '$1' | ${GM2CALC} --slha-input-file=-"
}

# detailed output for a parameter point with tachyons
test_detailed_output_with_problems() {
    printf "%s" "test_detailed_output_with_problems"
    expect_output 0 "Problem: .*tachyon" run_with_config gm2calc "$1" " 0 1\n 1 2\n 3 1\n"
}

# run tests
test_help_output
test_version_output
test_no_input_source "gm2calc"
test_no_input_source "slha"
test_no_input_source "thdm"
test_detailed_output "gm2calc" "${BASEDIR}/../input/example.gm2"
test_detailed_output "slha" "${BASEDIR}/../input/example.slha"
test_detailed_output "thdm" "${BASEDIR}/../input/example.thdm"
test_gm2calc_output "gm2calc" "${BASEDIR}/../input/example.gm2"
test_gm2calc_output "slha" "${BASEDIR}/../input/example.slha"
test_gm2calc_output "thdm" "${BASEDIR}/../input/example.thdm"
test_nmssmtools_output "gm2calc" "${BASEDIR}/../input/example.gm2"
test_nmssmtools_output "slha" "${BASEDIR}/../input/example.slha"
test_nmssmtools_output "thdm" "${BASEDIR}/../input/example.thdm"
test_spheno_output "gm2calc" "${BASEDIR}/../input/example.gm2"
test_spheno_output "slha" "${BASEDIR}/../input/example.slha"
test_spheno_output "thdm" "${BASEDIR}/../input/example.thdm"
test_unrecognized_option
test_input_from_file "gm2calc" "${BASEDIR}/../input/example.gm2"
test_input_from_file "slha" "${BASEDIR}/../input/example.slha"
test_input_from_file "thdm" "${BASEDIR}/../input/example.thdm"
test_missing_input_file
test_uncertainty "gm2calc" "${BASEDIR}/../input/example.gm2" 0
test_uncertainty "gm2calc" "${BASEDIR}/../input/example.gm2" 1
test_uncertainty "thdm" "${BASEDIR}/../input/example.thdm" 0
test_uncertainty "thdm" "${BASEDIR}/../input/example.thdm" 1
test_no_tan_beta_resummation "gm2calc" "${BASEDIR}/../input/example.gm2"
test_verbose_output "gm2calc" "${BASEDIR}/../input/example.gm2"
test_verbose_output "thdm" "${BASEDIR}/../input/example.thdm"
test_invalid_config "gm2calc" "${BASEDIR}/../input/example.gm2" " 1 3\n" "unsupported loop order"
test_invalid_config "gm2calc" "${BASEDIR}/../input/example.gm2" " 0 1.5\n" "unsupported output format"
test_invalid_config "gm2calc" "${BASEDIR}/../input/example.gm2" " 2 0.5\n" "unsupported tan\(beta\) resummation flag"
test_unrecognized_entry "gm2calc" "${BASEDIR}/../input/example.gm2" "GM2CalcConfig"
test_unrecognized_entry "gm2calc" "${BASEDIR}/../input/example.gm2" "GM2CalcInput"
test_unrecognized_entry "gm2calc" "${BASEDIR}/../input/example.gm2" "SMINPUTS"
test_unrecognized_entry "slha" "${BASEDIR}/../input/example.slha" "SMINPUTS"
test_unrecognized_entry "slha" "${BASEDIR}/../input/example.slha" "MSOFT" "Q= 1000"
test_non_numeric_input "${BASEDIR}/../input/example.gm2"
test_missing_hmix_scale "${BASEDIR}/../input/example.slha"
test_error_in_spinfo "${BASEDIR}/test_points/problems_funcs_M1_zero.in"
test_warning_in_spinfo "${BASEDIR}/../input/example.slha"
test_detailed_output_with_problems "${BASEDIR}/test_points/problems_funcs_Fa_Fb.in"

count=$(expr $errors + $passes)

if [ $errors -eq 0 ] ; then
    echo "Test result: OK [${passes}/${count}]"
else
    echo "Test result: FAIL [${passes}/${count}]"
fi

exit ${errors}
