// ====================================================================
// This file is part of GM2Calc.
//
// GM2Calc is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published
// by the Free Software Foundation, either version 3 of the License,
// or (at your option) any later version.
//
// GM2Calc is distributed in the hope that it will be useful, but
// WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
// General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with GM2Calc.  If not, see
// <http://www.gnu.org/licenses/>.
// ====================================================================

/**
 * @file gm2calc.cpp
 * @brief Command line program gm2calc.x, which reads the input from an
 * SLHA-like file, calculates a_mu and its uncertainty and writes the
 * result.
 *
 * The program flow is: parse the command line, read the
 * configuration and the model from the input, then write the result
 * in the chosen output format (minimal, detailed or SLHA).
 */

#include "gm2calc/gm2_1loop.hpp"
#include "gm2calc/gm2_2loop.hpp"
#include "gm2calc/gm2_error.hpp"
#include "gm2calc/gm2_uncertainty.hpp"
#include "gm2calc/gm2_version.h"
#include "gm2calc/MSSMNoFV_onshell.hpp"
#include "gm2calc/THDM.hpp"

#include "MSSMNoFV/gm2_1loop_helpers.hpp"
#include "MSSMNoFV/gm2_2loop_helpers.hpp"
#include "gm2_config_options.hpp"
#include "gm2_log.hpp"
#include "gm2_slha_io.hpp"

#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>

namespace {

using gm2calc::Config_options;

// ====================================================================
// command line
// ====================================================================

/// input format, chosen on the command line
enum class Input_type { SLHA, GM2Calc, THDM };

/// what the program should do, according to the command line
enum class Cmd_line_action { Run, Print_help, Print_version };

/// command line options
struct Cmd_line_options {
   Cmd_line_action action{Cmd_line_action::Run}; ///< what to do
   std::string input_source;            ///< file name or `-' for stdin
   Input_type input_type{Input_type::SLHA}; ///< input format
};

/// error in the command line options
class Cmd_line_error : public std::runtime_error {
public:
   using std::runtime_error::runtime_error;
};

bool starts_with(const std::string& str, const std::string& prefix)
{
   return str.compare(0, prefix.size(), prefix) == 0;
}

void print_usage(const char* program_name)
{
   std::cout <<
      "Usage: " << program_name << " [options]\n"
      "Options:\n"
      "  --slha-input-file=<source>      SLHA input source (file name or - for stdin)\n"
      "  --gm2calc-input-file=<source>   GM2Calc input source (file name or - for stdin)\n"
      "  --thdm-input-file=<source>      THDM input source (file name or - for stdin)\n"
      "  --help,-h                       print this help message\n"
      "  --version,-v                    print version number"
      "\n";
}

/**
 * Parses the command line options.  The options are processed in
 * order: --help and --version take effect immediately, i.e. the
 * remaining options are ignored.
 *
 * @param argc number of command line arguments
 * @param argv array of command line arguments
 *
 * @return command line options
 * @throw Cmd_line_error for an unknown option, if more than one input
 * file is given or if no input source is given
 */
Cmd_line_options get_cmd_line_options(int argc, const char* argv[])
{
   static const struct {
      const char* prefix;
      Input_type input_type;
   } input_file_options[] = {
      { "--slha-input-file="   , Input_type::SLHA    },
      { "--gm2calc-input-file=", Input_type::GM2Calc },
      { "--thdm-input-file="   , Input_type::THDM    }
   };

   Cmd_line_options options;
   bool have_input_file = false;

   for (int i = 1; i < argc; ++i) {
      const std::string option(argv[i]);
      bool processed = false;

      for (const auto& ifo: input_file_options) {
         const std::string prefix(ifo.prefix);
         if (starts_with(option, prefix)) {
            if (have_input_file) {
               throw Cmd_line_error("Only one input file may be given: " + option);
            }
            options.input_source = option.substr(prefix.length());
            options.input_type = ifo.input_type;
            have_input_file = true;
            processed = true;
            break;
         }
      }

      if (processed) {
         continue;
      }

      if (option == "--help" || option == "-h") {
         options.action = Cmd_line_action::Print_help;
         return options;
      }

      if (option == "--version" || option == "-v") {
         options.action = Cmd_line_action::Print_version;
         return options;
      }

      throw Cmd_line_error("Unrecognized command line option: " + option);
   }

   if (options.input_source.empty()) {
      throw Cmd_line_error(
         std::string("No input source given!\n") +
         "Examples: \n" +
         "   " + argv[0] + " --slha-input-file=<file>     # MSSM SLHA input\n"
         "   " + argv[0] + " --gm2calc-input-file=<file>  # MSSM GM2Calc input\n"
         "   " + argv[0] + " --thdm-input-file=<file>     # THDM input");
   }

   return options;
}

/**
 * Returns the default output format for the given input format: the
 * detailed output for the GM2Calc input format, otherwise the SLHA
 * output with a_mu in the block GM2CalcOutput.
 */
Config_options::E_output_format default_output_format(Input_type input_type)
{
   return input_type == Input_type::GM2Calc ? Config_options::Detailed
                                            : Config_options::GM2Calc;
}

// ====================================================================
// reading the model
// ====================================================================

/**
 * Creates the MSSMNoFV model from the SLHA i/o object: in the SLHA
 * input format the DR-bar parameters are converted to the on-shell
 * scheme, in the GM2Calc input format the masses are calculated from
 * the given on-shell parameters.
 */
gm2calc::MSSMNoFV_onshell read_mssmnofv(const gm2calc::GM2_slha_io& slha_io,
                                        Input_type input_type,
                                        const Config_options& options)
{
   gm2calc::MSSMNoFV_onshell model;
   model.do_force_output(options.force_output);
   model.set_verbose_output(options.verbose_output);

   if (input_type == Input_type::SLHA) {
      slha_io.fill_slha(model);
      model.convert_to_onshell();
   } else {
      slha_io.fill_gm2calc(model);
      model.calculate_masses();
   }

   return model;
}

/**
 * Creates the THDM from the SLHA i/o object.  The basis (mass or
 * gauge basis) is determined from the parameters that are set.
 *
 * @throw gm2calc::EInvalidInput if both or none of the bases are given
 */
gm2calc::THDM read_thdm(const gm2calc::GM2_slha_io& slha_io,
                        const Config_options& options)
{
   gm2calc::SM sm;
   gm2calc::thdm::Mass_basis mass_basis;
   gm2calc::thdm::Gauge_basis gauge_basis;
   slha_io.fill(sm);
   slha_io.fill(mass_basis);
   slha_io.fill(gauge_basis);

   gm2calc::thdm::Config config;
   config.force_output = options.force_output;
   config.running_couplings = options.running_couplings;

   const bool is_mass_basis =
      mass_basis.mh != 0 || mass_basis.mH != 0 || mass_basis.mA != 0 ||
      mass_basis.mHp != 0 || mass_basis.sin_beta_minus_alpha != 0;
   const bool is_gauge_basis =
      gauge_basis.lambda.head<5>().cwiseAbs().maxCoeff() != 0;

   if (is_mass_basis && !is_gauge_basis) {
      return gm2calc::THDM(mass_basis, sm, config);
   }
   if (is_gauge_basis && !is_mass_basis) {
      return gm2calc::THDM(gauge_basis, sm, config);
   }

   throw gm2calc::EInvalidInput("Cannot distinguish between mass and gauge basis.");
}

// ====================================================================
// calculation of a_mu and its uncertainty
// ====================================================================

/// calculates a_mu up to the configured loop order, with or without tan(beta) resummation
double calculate_amu(const gm2calc::MSSMNoFV_onshell& model,
                     const Config_options& options)
{
   double result = 0.0;

   if (options.loop_order > 0) {
      result += options.tanb_resummation
                   ? gm2calc::calculate_amu_1loop(model)
                   : gm2calc::calculate_amu_1loop_non_tan_beta_resummed(model);
   }
   if (options.loop_order > 1) {
      result += options.tanb_resummation
                   ? gm2calc::calculate_amu_2loop(model)
                   : gm2calc::calculate_amu_2loop_non_tan_beta_resummed(model);
   }

   return result;
}

/// calculates a_mu up to the configured loop order
double calculate_amu(const gm2calc::THDM& model, const Config_options& options)
{
   double result = 0.0;

   if (options.loop_order > 0) {
      result += gm2calc::calculate_amu_1loop(model);
   }
   if (options.loop_order > 1) {
      result += gm2calc::calculate_amu_2loop(model);
   }

   return result;
}

/// calculates the uncertainty of a_mu at the configured loop order (0, 1 or 2)
template <class Model>
double calculate_uncertainty(const Model& model, const Config_options& options)
{
   switch (options.loop_order) {
   case 0:
      return gm2calc::calculate_uncertainty_amu_0loop(model);
   case 1:
      return gm2calc::calculate_uncertainty_amu_1loop(model);
   default:
      return gm2calc::calculate_uncertainty_amu_2loop(model);
   }
}

/**
 * Checks that a calculated value is finite.  Missing or unphysical
 * input parameters (e.g. zero masses) can lead to NaN or infinite
 * results, which must not be reported as a valid result.  If output
 * is forced, a warning is printed instead.
 *
 * @param value calculated value
 * @param name name of the value
 * @param options configuration options
 *
 * @return value
 * @throw gm2calc::EPhysicalProblem if value is NaN or infinite and
 * output is not forced
 */
double check_finite(double value, const std::string& name,
                    const Config_options& options)
{
   if (!std::isfinite(value)) {
      const std::string msg = name + " is not finite (" +
         std::to_string(value) + "), please check the input parameters";
      if (!options.force_output) {
         throw gm2calc::EPhysicalProblem(msg);
      }
      WARNING(msg);
   }
   return value;
}

/// a_mu and its uncertainty
struct Amu_result {
   double amu{0.0};  ///< a_mu
   double damu{0.0}; ///< uncertainty of a_mu (0 if not calculated)
};

/**
 * Checks that a_mu and its uncertainty are finite, always in this
 * order, so that the same error is reported in all output formats.
 */
Amu_result check_finite(const Amu_result& result, const Config_options& options)
{
   check_finite(result.amu, "a_mu", options);
   check_finite(result.damu, "uncertainty of a_mu", options);
   return result;
}

/**
 * Calculates a_mu and, if requested, its uncertainty for the
 * configured loop order and checks that both are finite.
 */
template <class Model>
Amu_result calculate_result(const Model& model, const Config_options& options)
{
   Amu_result result;
   result.amu = calculate_amu(model, options);
   if (options.calculate_uncertainty) {
      result.damu = calculate_uncertainty(model, options);
   }
   return check_finite(result, options);
}

/// a_mu at 1- and 2-loop level without tan(beta) resummation and the 2-loop tan(beta) correction
struct Amu_non_tan_beta_resummed {
   double amu_1l{0.0};
   double amu_2l{0.0};
   double amu_2l_tanb_approx{0.0}; ///< 2-loop tan(beta) correction, amu_1l * (tan_beta_cor - 1)
   std::string error; ///< error message, empty if no error occurred
};

/**
 * Calculates a_mu without tan(beta) resummation and the 2-loop
 * tan(beta) correction derived from it.  If the calculation fails, it
 * is repeated with forced output and the error message is returned.
 *
 * @param model the model
 * @param tan_beta_cor tan(beta) correction factor 1/(1 + Delta_mu)
 */
Amu_non_tan_beta_resummed calculate_amu_non_tan_beta_resummed(
   const gm2calc::MSSMNoFV_onshell& model, double tan_beta_cor)
{
   Amu_non_tan_beta_resummed result;

   try {
      gm2calc::MSSMNoFV_onshell model_except(model);
      model_except.do_force_output(false);
      result.amu_1l = gm2calc::calculate_amu_1loop_non_tan_beta_resummed(model_except);
      result.amu_2l = gm2calc::calculate_amu_2loop_non_tan_beta_resummed(model_except);
   } catch (const gm2calc::Error& error) {
      result.error = error.what();
      gm2calc::MSSMNoFV_onshell model_no_except(model);
      model_no_except.do_force_output(true);
      result.amu_1l = gm2calc::calculate_amu_1loop_non_tan_beta_resummed(model_no_except);
      result.amu_2l = gm2calc::calculate_amu_2loop_non_tan_beta_resummed(model_no_except);
   }

   result.amu_2l_tanb_approx = (tan_beta_cor - 1.) * result.amu_1l;

   return result;
}

// ====================================================================
// problems
// ====================================================================

/**
 * Prints the problems and warnings of the MSSMNoFV to stderr.
 *
 * @return exit code: EXIT_FAILURE if there is a problem (possible
 * only with forced output), EXIT_SUCCESS otherwise
 */
int report_problems(const gm2calc::MSSMNoFV_onshell& model)
{
   const auto& problems = model.get_problems();

   if (problems.have_problem() || problems.have_warning()) {
      std::cerr << problems << '\n';
   }

   return problems.have_problem() ? EXIT_FAILURE : EXIT_SUCCESS;
}

/**
 * The problems of the THDM are not printed here, because the THDM
 * prints them itself as a warning when it is created with forced
 * output (without forced output it throws).
 *
 * @return exit code: EXIT_FAILURE if there is a problem (possible
 * only with forced output), EXIT_SUCCESS otherwise
 */
int report_problems(const gm2calc::THDM& model)
{
   return model.get_problems().have_problem() ? EXIT_FAILURE : EXIT_SUCCESS;
}

// ====================================================================
// output
// ====================================================================

/// formats a_mu (or its uncertainty) in scientific notation
std::string format_amu(double amu, int width = 15)
{
   std::ostringstream ostr;
   ostr << std::scientific << std::setprecision(8) << std::setw(width) << amu;
   return ostr.str();
}

/// formats the ratio value/reference in percent
std::string format_percent(double value, double reference)
{
   std::ostringstream ostr;
   ostr << std::fixed << std::setprecision(1) << 100. * value / reference;
   return ostr.str();
}

/// formats the share of value in the full 1L + 2L result
std::string format_share(double value, double amu_best)
{
   return " (" + format_percent(value, amu_best) + "% of full 1L + 2L result)";
}

/// formats an entry of the detailed output: indented label followed by the value
std::string format_entry(const std::string& label, double amu)
{
   std::ostringstream ostr;
   ostr << "   " << std::left << std::setw(10) << label << format_amu(amu);
   return ostr.str();
}

/// header with the best value of a_mu and its uncertainty
std::string format_header(const std::string& title, double amu, double damu)
{
   const std::string line(68, '=');
   return line + "\n   " + title + " = " + format_amu(amu) + " +- " +
      format_amu(damu, 14) + '\n' + line + "\n\n";
}

/// section header of the detailed output
std::string format_section(const std::string& title)
{
   const std::string line(30, '=');
   return line + "\n   " + title + '\n' + line + "\n\n";
}

const char* const separator = "   -------------------------------\n";

/// prints a_mu or, if requested, its uncertainty as a single number
void print_minimal(const Amu_result& result, const Config_options& options)
{
   const double value = options.calculate_uncertainty ? result.damu : result.amu;
   std::cout << std::scientific << std::setprecision(8) << value << '\n';
}

/**
 * Prints the detailed a_mu calculation in the MSSMNoFV: 1-loop and
 * 2-loop with and without tan(beta) resummation and the individual
 * contributions.
 */
void print_detailed(const gm2calc::MSSMNoFV_onshell& model,
                    const Config_options& options)
{
   const auto& problems = model.get_problems();
   const std::string problems_str = problems.have_problem()
      ? problems.get_problems() + " (with tan(beta) resummation)\n\n" : "";

   const double amu_1l = gm2calc::calculate_amu_1loop(model);
   const double amu_2l_photonic_chipm = gm2calc::amu2LChipmPhotonic(model);
   const double amu_2l_photonic_chi0 = gm2calc::amu2LChi0Photonic(model);
   const double amu_2l_a_sfermion = gm2calc::amu2LaSferm(model);
   const double amu_2l_a_cha = gm2calc::amu2LaCha(model);
   const double amu_2l_ferm_sferm_approx = gm2calc::amu2LFSfapprox(model);
   const double amu_2l = gm2calc::calculate_amu_2loop(model);
   const double amu_2l_uncertainty = gm2calc::calculate_uncertainty_amu_2loop(model);
   const double tan_beta_cor = gm2calc::tan_beta_cor(model);

   const auto non_resummed = calculate_amu_non_tan_beta_resummed(model, tan_beta_cor);
   const std::string non_resummed_error =
      non_resummed.error.empty() ? "" : " (" + non_resummed.error + ")";

   const double amu_best = amu_1l + amu_2l;
   check_finite(Amu_result{amu_best, amu_2l_uncertainty}, options);

   std::ostream& out = std::cout;

   out << format_header("amu (1-loop + 2-loop best)", amu_best, amu_2l_uncertainty)
       << problems_str
       << format_section("amu (1-loop) corrections");

   out << "full 1L with tan(beta) resummation:\n"
       << format_entry("chi^0", gm2calc::amu1LChi0(model)) << '\n'
       << format_entry("chi^+-", gm2calc::amu1LChipm(model)) << '\n'
       << separator
       << format_entry("sum", amu_1l) << format_share(amu_1l, amu_best) << "\n\n";

   out << "full 1L without tan(beta) resummation:\n"
       << format_entry("", non_resummed.amu_1l) << non_resummed_error << "\n\n";

   out << "1L approximation with tan(beta) resummation:\n"
       << format_entry("W-H-nu", gm2calc::amu1LWHnu(model) * tan_beta_cor) << '\n'
       << format_entry("W-H-muL", gm2calc::amu1LWHmuL(model) * tan_beta_cor) << '\n'
       << format_entry("B-H-muL", gm2calc::amu1LBHmuL(model) * tan_beta_cor) << '\n'
       << format_entry("B-H-muR", gm2calc::amu1LBHmuR(model) * tan_beta_cor) << '\n'
       << format_entry("B-muL-muR", gm2calc::amu1LBmuLmuR(model) * tan_beta_cor) << '\n'
       << separator
       << format_entry("sum", gm2calc::amu1Lapprox(model)) << "\n\n";

   out << format_section("amu (2-loop) corrections");

   out << "2L best with tan(beta) resummation:\n"
       << format_entry("", amu_2l) << format_share(amu_2l, amu_best) << "\n\n";

   out << "2L best without tan(beta) resummation:\n"
       << format_entry("", non_resummed.amu_2l) << non_resummed_error << "\n\n";

   const double amu_2l_photonic = amu_2l_photonic_chipm + amu_2l_photonic_chi0;
   out << "photonic with tan(beta) resummation:\n"
       << format_entry("chi^0", amu_2l_photonic_chi0) << '\n'
       << format_entry("chi^+-", amu_2l_photonic_chipm) << '\n'
       << separator
       << format_entry("sum", amu_2l_photonic) << format_share(amu_2l_photonic, amu_best) << "\n\n";

   out << "fermion/sfermion approximation with tan(beta) resummation:\n"
       << format_entry("W-H-nu", gm2calc::amu2LWHnu(model) * tan_beta_cor) << '\n'
       << format_entry("W-H-muL", gm2calc::amu2LWHmuL(model) * tan_beta_cor) << '\n'
       << format_entry("B-H-muL", gm2calc::amu2LBHmuL(model) * tan_beta_cor) << '\n'
       << format_entry("B-H-muR", gm2calc::amu2LBHmuR(model) * tan_beta_cor) << '\n'
       << format_entry("B-muL-muR", gm2calc::amu2LBmuLmuR(model) * tan_beta_cor) << '\n'
       << separator
       << format_entry("sum", amu_2l_ferm_sferm_approx)
       << format_share(amu_2l_ferm_sferm_approx, amu_best) << "\n\n";

   const double amu_2l_a = amu_2l_a_sfermion + amu_2l_a_cha;
   out << "2L(a) (1L insertions into 1L SM diagram) with tan(beta) resummation:\n"
       << format_entry("sfermion", amu_2l_a_sfermion) << '\n'
       << format_entry("cha^+-", amu_2l_a_cha) << '\n'
       << separator
       << format_entry("sum", amu_2l_a) << format_share(amu_2l_a, amu_best) << "\n\n";

   out << "tan(beta) correction:\n"
          "   amu(1L) * (1 / (1 + Delta_mu) - 1) = " << format_amu(non_resummed.amu_2l_tanb_approx)
       << " (" << format_percent(non_resummed.amu_2l_tanb_approx, non_resummed.amu_1l) << "%)\n";
}

/**
 * Prints the detailed a_mu calculation in the THDM: 1-loop and
 * 2-loop (bosonic and fermionic) contributions.
 */
void print_detailed(const gm2calc::THDM& model, const Config_options& options)
{
   const double amu_1l = gm2calc::calculate_amu_1loop(model);
   const double amu_2l = gm2calc::calculate_amu_2loop(model);
   const double amu_2l_B = gm2calc::calculate_amu_2loop_bosonic(model);
   const double amu_2l_F = gm2calc::calculate_amu_2loop_fermionic(model);
   const double amu_2l_uncertainty = gm2calc::calculate_uncertainty_amu_2loop(model);
   const double amu_best = amu_1l + amu_2l;
   check_finite(Amu_result{amu_best, amu_2l_uncertainty}, options);

   std::cout
      << format_header("amu (1-loop + 2-loop)", amu_best, amu_2l_uncertainty)
      << format_section("amu (1-loop) corrections")
      << "full 1L: " << format_amu(amu_1l) << format_share(amu_1l, amu_best) << "\n\n"
      << format_section("amu (2-loop) corrections")
      << "bosonic   2L: " << format_amu(amu_2l_B) << " (" << format_percent(amu_2l_B, amu_2l) << "% of 2L result)\n"
      << "fermionic 2L: " << format_amu(amu_2l_F) << " (" << format_percent(amu_2l_F, amu_2l) << "% of 2L result)\n"
      << "sum         : " << format_amu(amu_2l) << format_share(amu_2l, amu_best) << '\n';
}

/// fills the SPINFO block with the program name, version and the given message
void fill_spinfo(gm2calc::GM2_slha_io& slha_io, unsigned key, const std::string& message)
{
   slha_io.fill_block_entry("SPINFO", 1, "GM2Calc");
   slha_io.fill_block_entry("SPINFO", 2, GM2CALC_VERSION);
   slha_io.fill_block_entry("SPINFO", key, message);
}

/**
 * Writes a_mu (and its uncertainty, if requested) to the SLHA i/o
 * object, together with the input, and prints it.  The output block
 * of a_mu depends on the output format.
 */
template <class Model>
void write_slha(const Model& model, const Amu_result& result,
                const Config_options& options, gm2calc::GM2_slha_io& slha_io)
{
   const std::string amu_comment = "Delta(g-2)_muon/2";

   switch (options.output_format) {
   case Config_options::NMSSMTools:
      slha_io.fill_block_entry("LOWEN", 6, result.amu, amu_comment);
      break;
   case Config_options::SPheno:
      slha_io.fill_block_entry("SPhenoLowEnergy", 21, result.amu, amu_comment);
      break;
   default:
      slha_io.fill_block_entry("GM2CalcOutput", 0, result.amu, amu_comment);
      break;
   }

   if (options.calculate_uncertainty) {
      slha_io.fill_block_entry("GM2CalcOutput", 1, result.damu,
                               "uncertainty of Delta(g-2)_muon/2");
   }

   if (model.get_problems().have_warning()) {
      fill_spinfo(slha_io, 3, model.get_problems().get_warnings());
   }

   slha_io.write_to_stream(std::cout);
}

/**
 * Prints the model (verbose output) and its problems to stderr and
 * the result in the configured output format to stdout.
 *
 * @return exit code
 */
template <class Model>
int write_output(const Model& model, const Config_options& options,
                 gm2calc::GM2_slha_io& slha_io)
{
   if (options.verbose_output) {
      VERBOSE(model);
   }

   const int exit_code = report_problems(model);

   switch (options.output_format) {
   case Config_options::Minimal:
      print_minimal(calculate_result(model, options), options);
      break;
   case Config_options::Detailed:
      print_detailed(model, options);
      break;
   default:
      write_slha(model, calculate_result(model, options), options, slha_io);
      break;
   }

   return exit_code;
}

/**
 * Prints an error: in the SLHA output formats in the SPINFO block
 * (together with the input), otherwise to stderr.
 */
void print_error(const gm2calc::Error& error, gm2calc::GM2_slha_io& slha_io,
                 const Config_options& options)
{
   switch (options.output_format) {
   case Config_options::NMSSMTools:
   case Config_options::SPheno:
   case Config_options::GM2Calc:
      fill_spinfo(slha_io, 4, error.what());
      slha_io.write_to_stream(std::cout);
      break;
   default:
      ERROR(error.what());
      break;
   }
}

} // anonymous namespace

int main(int argc, const char* argv[])
{
   Cmd_line_options cmd_line_options;

   try {
      cmd_line_options = get_cmd_line_options(argc, argv);
   } catch (const Cmd_line_error& error) {
      ERROR(error.what());
      return EXIT_FAILURE;
   }

   switch (cmd_line_options.action) {
   case Cmd_line_action::Print_help:
      print_usage(argv[0]);
      return EXIT_SUCCESS;
   case Cmd_line_action::Print_version:
      std::cout << GM2CALC_VERSION << '\n';
      return EXIT_SUCCESS;
   case Cmd_line_action::Run:
      break;
   }

   const Input_type input_type = cmd_line_options.input_type;

   gm2calc::GM2_slha_io slha_io;
   Config_options options;
   options.output_format = default_output_format(input_type);

   try {
      slha_io.read_from_source(cmd_line_options.input_source);
      slha_io.fill(options);

      switch (input_type) {
      case Input_type::SLHA:
      case Input_type::GM2Calc:
         return write_output(read_mssmnofv(slha_io, input_type, options), options, slha_io);
      case Input_type::THDM:
         return write_output(read_thdm(slha_io, options), options, slha_io);
      }
   } catch (const gm2calc::Error& error) {
      print_error(error, slha_io, options);
   }

   return EXIT_FAILURE;
}
