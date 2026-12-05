/**
 * @file feasopt_lp.h
 * @brief Backend-agnostic replacement for CPXfeasopt in the mode KernelPump uses.
 *
 * KernelPump's kernel repair asks for the smallest set of inactive binaries (upper bound fixed to 0)
 * whose upper bounds must be relaxed for the kernel LP to become feasible. CPLEX answers it with
 * CPXfeasopt in MIN_SUM mode and unit penalties on those upper bounds. Without a native FeasOpt, the
 * same problem is the LP
 *
 *     min  sum_{j inactive} x_j   s.t. the model's rows and bounds, with ub_j removed for j inactive
 *
 * because the amount by which x_j exceeds its upper bound 0 is x_j itself. This works through
 * MIPModelI only, so any backend can use it (MipsterModel and HighsModel do).
 */

#ifndef KERNELPUMP_FEASOPT_LP_H
#define KERNELPUMP_FEASOPT_LP_H

#include "mipmodel.h"
#include <vector>

/**
 * Fills conflicting_vars with the inactive binaries that take a positive value in an optimal
 * solution of the LP above, solved on a clone of model (model itself is not modified). Leaves it
 * empty when that LP is infeasible or not solved. conflicting_constraints is cleared and stays empty
 * (MIN_SUM relaxes bounds only).
 */
void feasOptMinSumByLP(const MIPModelI &model, const boost::dynamic_bitset<> &inactive_binary_vars,
					   std::vector<int> &conflicting_constraints, std::vector<int> &conflicting_vars);

#endif /* KERNELPUMP_FEASOPT_LP_H */
