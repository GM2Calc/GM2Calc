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
    local code="$1" pattern="$2" out status
    shift 2
    out=$("$@" 2>&1)
    status=$?
    if [ ${status} -eq ${code} ] && printf "%s" "${out}" | grep -qE -- "${pattern}" ; then
        printf "%s\n" " [OK]"
        passes=$(expr $passes + 1)
    else
        printf "%s\n" " [FAIL] (exit code ${status}, expected ${code}; pattern: ${pattern})"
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

# only one input file may be given
test_multiple_input_files() {
    printf "%s" "test_multiple_input_files"
    expect_output 1 "Only one input file may be given" \
        ${GM2CALC} "--slha-input-file=$1" "--thdm-input-file=$2"
}

# options are processed in order: --help takes effect immediately
test_help_before_invalid_option() {
    printf "%s" "test_help_before_invalid_option"
    expect_output 0 "Usage:" ${GM2CALC} --help --unknown-option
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

# THDM with tachyons (gauge basis with negative m_{12}^2): with forced
# output the result is written, but the problem is reported on stderr
# and the exit code is 1, as for the MSSM
test_thdm_problems_force_output() {
    printf "%s" "test_thdm_problems_force_output"
    expect_output 1 "Problem: .*tachyon" \
        sh -c "printf 'Block GM2CalcConfig\n 3 1\nBlock MINPAR\n 3 3\n 11 0.7\n 12 0.6\n 13 0.5\n 14 0.4\n 15 0.3\n 18 -40000\n 24 2\n' | ${GM2CALC} --thdm-input-file=-"
}

# massless light fermions u, d and e in the THDM yield a finite a_mu
test_thdm_massless_light_fermions() {
    printf "%s" "test_thdm_massless_light_fermions"
    expect_output 0 "0 +-?[0-9]\.[0-9]+E[-+][0-9]+ +# Delta\(g-2\)_muon/2" \
        sh -c "sed -e 's/^\( *11  *\)[^ ][^ ]*/\1 0/' \
                   -e 's/^\( *21  *\)[^ ][^ ]*/\1 0/' \
                   -e 's/^\( *22  *\)[^ ][^ ]*/\1 0/' '$1' | ${GM2CALC} --thdm-input-file=-"
}

# invalid input must yield an error with the expected message $6;
# $1: input type, $2: input file, $3: sed command to modify the
# input, $4: GM2CalcConfig entries, $5: description
# runs GM2Calc with input file $2 (format $1), modified by the sed
# script $3, with the GM2CalcConfig block replaced by the entries $4
run_modified_input() {
    sh -c "{ awk '/^[Bb]lock/ { skip = (\$2 == \"GM2CalcConfig\") } !skip' '$2' | sed '$3'
             printf 'Block GM2CalcConfig\n$4'; } | ${GM2CALC} --$1-input-file=-"
}

# expects an error (exit code 1) for the modified input (see
# run_modified_input), whose error message (Error: line or entry 4
# of Block SPINFO) contains the keyword $6 as a whole word (case-insensitive extended regular expression, usually
# the name of the invalid parameter), and that the generic "a_mu is
# not finite" message does not appear, i.e. that the specific input
# check has been triggered.  The full wording of the message is
# deliberately not tested, so that it can be changed without
# adapting this test.
test_invalid_input() {
    local out status msg nw
    printf "%s" "test_invalid_input $1 $5"
    out=$(run_modified_input "$1" "$2" "$3" "$4" 2>&1)
    status=$?
    msg=$(printf "%s\n" "${out}" | awk '
        /^[Bb]lock/ { spinfo = (toupper($2) == "SPINFO"); next }
        spinfo && $1 == "4" { sub(/^ *4 +/, ""); print }
        /^Error:/ { print }')
    nw='[^[:alnum:]_]'
    if [ ${status} -eq 1 ] \
           && printf "%s" "${msg}" | grep -qiE -- "(^|${nw})$6(${nw}|\$)" \
           && ! printf "%s" "${out}" | grep -q -- "not finite" ; then
        printf "%s\n" " [OK]"
        passes=$(expr $passes + 1)
    else
        printf "%s\n" " [FAIL] (exit code ${status}, expected 1; keyword: $6; message: ${msg})"
        errors=$(expr $errors + 1)
    fi
}

# expects the generic "a_mu is not finite" error for the modified
# input (see run_modified_input)
test_non_finite_amu() {
    printf "%s" "test_non_finite_amu $1 $5"
    expect_output 1 "a_mu is not finite" run_modified_input "$1" "$2" "$3" "$4"
}

# with force output a non-finite a_mu is printed together with a warning
test_not_finite_force_output() {
    printf "%s" "test_not_finite_force_output"
    expect_output 0 "Warning: a_mu is not finite" \
        sh -c "{ awk '/^[Bb]lock/ { skip = (\$2 == \"GM2CalcConfig\") } !skip' '$1' | sed '/# msq(2,2)/d'
                 printf 'Block GM2CalcConfig\n 0 0\n 3 1\n'; } | ${GM2CALC} --gm2calc-input-file=-"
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
test_multiple_input_files "${BASEDIR}/../input/example.slha" "${BASEDIR}/../input/example.thdm"
test_help_before_invalid_option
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
test_thdm_massless_light_fermions "${BASEDIR}/../input/example.thdm"
test_thdm_problems_force_output
test_not_finite_force_output "${BASEDIR}/../input/example.gm2"
test_invalid_input "gm2calc" "${BASEDIR}/../input/example.gm2" "/# msq(2,2)/d" " 0 0\\n 5 0\\n" "missing msq(2,2), minimal output" "mq2\\(2,2\\)"
test_invalid_input "gm2calc" "${BASEDIR}/../input/example.gm2" "/# msq(2,2)/d" " 0 0\\n 5 1\\n" "missing msq(2,2), minimal output with uncertainty" "mq2\\(2,2\\)"
test_invalid_input "gm2calc" "${BASEDIR}/../input/example.gm2" "/# msq(2,2)/d" " 0 1\\n" "missing msq(2,2), detailed output" "mq2\\(2,2\\)"
test_invalid_input "gm2calc" "${BASEDIR}/../input/example.gm2" "s/^ *0  *8.66360379E+02/ 0 0/" " 0 4\\n" "Q = 0" "Q"
test_invalid_input "gm2calc" "${BASEDIR}/../input/example.gm2" "s/^ *2  *0.00729735/ 2 -1/" " 0 4\\n" "alpha(0) < 0" "alpha\\(0\\)"
test_invalid_input "gm2calc" "${BASEDIR}/../input/example.gm2" "s/^ *13  *0.1056583715/ 13 -1/" " 0 4\\n" "muon mass < 0" "muon"
test_invalid_input "gm2calc" "${BASEDIR}/../input/example.gm2" "s/^ *5  *4.18 / 5 0 /" " 0 4\\n" "mb(mb) = 0" "mb\\(mb\\)"
test_invalid_input "gm2calc" "${BASEDIR}/../input/example.gm2" "s/^ *3  *0.1184/ 3 -1/" " 0 4\\n" "alpha_s < 0" "alpha_s"
test_invalid_input "gm2calc" "${BASEDIR}/../input/example.gm2" "s/^ *13  *225.076/ 13 1.0D+03/" " 0 4\\n" "Fortran exponent" "1\\.0D\\+03"
test_non_finite_amu "gm2calc" "${BASEDIR}/../input/example.gm2" "s/^ *4  *619.858/ 4 1e308/" " 0 4\\n" "overflow, GM2Calc output"
test_non_finite_amu "gm2calc" "${BASEDIR}/../input/example.gm2" "s/^ *4  *619.858/ 4 1e308/" " 0 1\\n" "overflow, detailed output"
test_invalid_input "slha" "${BASEDIR}/../input/example.slha" "/# mqL2(Q)/d" " 0 4\\n" "missing mqL2" "mq2\\(2,2\\)"
test_invalid_input "slha" "${BASEDIR}/../input/example.slha" "/# chargino(1)/d" " 0 4\\n" "missing chargino(1) pole mass" "MCha\\(1\\)"
test_invalid_input "slha" "${BASEDIR}/../input/example.slha" "s/^ *36  *1.50000000e+03 *# A0/ 36 0/" " 0 4\\n" "MA = 0" "MA"
test_invalid_input "slha" "${BASEDIR}/../input/example.slha" "s/^ *2  *3.93371545e+01/ 2 -1/" " 0 4\\n" "tan(beta) < 0" "tan\\(beta\\)"
test_invalid_input "slha" "${BASEDIR}/../input/example.slha" "s/^ *2  *3.93371545e+01/ 2 1/" " 0 4\\n" "tan(beta) = 1" "CP-even Higgs"
test_invalid_input "gm2calc" "${BASEDIR}/../input/example.gm2" "s/^ *3  *10  /  3 1  /" " 0 4\\n" "tan(beta) = 1" "CP-even Higgs"
test_invalid_input "thdm" "${BASEDIR}/../input/example.thdm" "s/^ *4  *9.11876000E+01/ 4 0/" " 0 4\\n" "MZ = 0, GM2Calc output" "MZ"
test_invalid_input "thdm" "${BASEDIR}/../input/example.thdm" "s/^ *4  *9.11876000E+01/ 4 0/" " 0 1\\n" "MZ = 0, detailed output" "MZ"
test_invalid_input "thdm" "${BASEDIR}/../input/example.thdm" "s/^ *4  *9.11876000E+01/ 4 50/" " 0 4\\n" "MZ < MW" "MW"
test_invalid_input "thdm" "${BASEDIR}/../input/example.thdm" "s/^ *1  *1.27934000E+02/ 1 0/" " 0 4\\n" "1/alpha_em = 0" "alpha_em"
test_invalid_input "thdm" "${BASEDIR}/../input/example.thdm" "s/^ *6  *1.73340000E+02/ 6 0/" " 0 4\\n" "mt = 0" "top"
test_invalid_input "thdm" "${BASEDIR}/../input/example.thdm" "s/^ *5  *4.18000000E+00/ 5 0/" " 0 4\\n" "mb = 0" "bottom"
test_invalid_input "thdm" "${BASEDIR}/../input/example.thdm" "s/^ *7  *1.77700000E+00/ 7 -1/" " 0 4\\n" "mtau < 0" "fermion"
test_invalid_input "thdm" "${BASEDIR}/../input/example.thdm" "s/^ *33  *125.09/ 33 0/" " 0 4\\n" "mh(SM) = 0" "Higgs"

count=$(expr $errors + $passes)

if [ $errors -eq 0 ] ; then
    echo "Test result: OK [${passes}/${count}]"
else
    echo "Test result: FAIL [${passes}/${count}]"
fi

exit ${errors}
