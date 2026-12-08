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
 * @file gm2_error_c.hpp
 * @brief Internal functions to store the message of the last error
 * that occurred in a C interface function, see gm2calc_error_message().
 */

#ifndef GM2_ERROR_C_HPP
#define GM2_ERROR_C_HPP

#include <string>

namespace gm2calc {

/// stores the message of the last error of a C interface function (in the current thread)
void set_c_error_message(const std::string&);

/// clears the message of the last error of a C interface function (in the current thread)
void clear_c_error_message();

} // namespace gm2calc

#endif
