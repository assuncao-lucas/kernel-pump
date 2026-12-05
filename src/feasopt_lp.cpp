/**
 * @file feasopt_lp.cpp
 * @brief FeasOpt MIN_SUM on the upper bounds of inactive binaries, as an LP. See feasopt_lp.h.
 */

#include "kernelpump/feasopt_lp.h"
#include <utils/floats.h>

using namespace dominiqs;

void feasOptMinSumByLP(const MIPModelI &model, const boost::dynamic_bitset<> &inactive_binary_vars,
					   std::vector<int> &conflicting_constraints, std::vector<int> &conflicting_vars)
{
	conflicting_vars.clear();
	conflicting_constraints.clear();

	std::unique_ptr<MIPModelI> work = model.clone();
	int n = work->ncols();
	std::vector<double> zeros(n, 0.0);
	std::vector<int> all(n);
	for (int j = 0; j < n; ++j)
		all[j] = j;
	work->objcoefs(n, all.data(), zeros.data());
	for (auto j = inactive_binary_vars.find_first(); j != boost::dynamic_bitset<>::npos; j = inactive_binary_vars.find_next(j))
	{
		work->ub(static_cast<int>(j), INFBOUND);
		work->objcoef(static_cast<int>(j), 1.0);
	}
	work->objSense(ObjSense::MIN);
	work->objOffset(0.0);
	work->switchToLP();
	work->lpopt('D', false, true);
	if (!work->isPrimalFeas())
		return;
	std::vector<double> x(n);
	work->sol(x.data());
	for (auto j = inactive_binary_vars.find_first(); j != boost::dynamic_bitset<>::npos; j = inactive_binary_vars.find_next(j))
		if (greaterThan(x[j], 0.0))
			conflicting_vars.push_back(static_cast<int>(j));
}
