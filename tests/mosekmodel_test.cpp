/**
 * @file mosekmodel_test.cpp
 * @brief Basic interface tests for MosekModel on small LP and MIP models.
 *
 * Usage: mosekmodel_test <scratch dir>
 */

#include "kernelpump/mosekmodel.h"
#include <cmath>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace
{
	int failures = 0;

	void check(bool condition, const std::string &message)
	{
		std::cout << (condition ? "  PASS  " : "  FAIL  ") << message << '\n';
		if (!condition)
			++failures;
	}

	bool approx(double a, double b, double tolerance = 1e-6)
	{
		return std::fabs(a - b) <= tolerance;
	}

	std::string writeFile(const std::string &directory, const std::string &name, const std::string &contents)
	{
		const std::string path = directory + "/" + name;
		std::ofstream output(path.c_str());
		if (!output)
			throw std::runtime_error("cannot create " + path);
		output << contents;
		if (!output)
			throw std::runtime_error("cannot write " + path);
		return path;
	}

	const char *TINY_MIP =
		"Maximize\n obj: x + y\nSubject To\n c1: x + 2 y <= 4\n c2: 3 x + y <= 6\n"
		"Bounds\n 0 <= x <= 10\n 0 <= y <= 10\nGeneral\n x y\nEnd\n";

	const char *INFEASIBLE_KERNEL =
		"Minimize\n obj: b1 + b2\nSubject To\n cover: b1 + b2 >= 1\n"
		"Bounds\n 0 <= b1 <= 1\n 0 <= b2 <= 1\nBinaries\n b1 b2\nEnd\n";

	const char *INFEASIBLE_MIP =
		"Minimize\n obj: b1 + b2\nSubject To\n cover: b1 + b2 >= 3\n"
		"Bounds\n 0 <= b1 <= 1\n 0 <= b2 <= 1\nBinaries\n b1 b2\nEnd\n";
}

int main(int argc, char **argv)
{
	if (argc != 2)
	{
		std::cerr << "usage: mosekmodel_test <scratch dir>\n";
		return 2;
	}

	try
	{
		const std::string mipPath = writeFile(argv[1], "mosek_tiny.lp", TINY_MIP);
		MosekModel lp;
		lp.readModel(mipPath);
		check(lp.ncols() == 2 && lp.nrows() == 2, "reads LP dimensions");
		check(lp.numIntegerAndBinaryCols() == 2, "reads integer column types");
		check(lp.objSense() == ObjSense::MAX, "reads objective sense");
		check(lp.presolve(), "accepts unsupported presolve as no reductions");
		check(!lp.presolvedModel(), "no presolved clone is returned");

		lp.switchToLP();
		check(lp.lpopt('D', false, true), "solves LP relaxation");
		check(lp.isPrimalFeas(), "LP solution is primal feasible");
		check(approx(lp.objval(), 2.8), "LP objective is correct");
		std::vector<double> x(2), reducedCosts(2);
		lp.sol(x.data());
		lp.reduced_costs(reducedCosts.data());
		check(approx(x[0], 1.6) && approx(x[1], 1.2), "LP primal solution is correct");
		check(std::isfinite(reducedCosts[0]) && std::isfinite(reducedCosts[1]), "LP reduced costs are available");

		const std::string clonePath = writeFile(argv[1], "mosek_tiny_mip.lp", TINY_MIP);
		MosekModel mip;
		mip.readModel(clonePath);
		check(mip.mipopt(), "solves MIP");
		check(mip.isPrimalFeas(), "MIP solution is primal feasible");
		check(approx(mip.objval(), 2.0), "MIP objective is correct");
		mip.sol(x.data());
		check(approx(x[0], std::round(x[0])) && approx(x[1], std::round(x[1])), "MIP solution is integral");

		MosekModel limited;
		limited.readModel(clonePath);
		limited.intParam(IntParam::SolutionLimit, 1);
		check(limited.mipopt(), "returns successfully at the solution limit");
		check(limited.isPrimalFeas() && !limited.isInfeasibleOrTimeReached(), "accepts a feasible MIP incumbent at the solution limit");

		const std::string infeasibleMipPath = writeFile(argv[1], "mosek_infeasible_mip.lp", INFEASIBLE_MIP);
		MosekModel infeasibleMip;
		infeasibleMip.readModel(infeasibleMipPath);
		check(infeasibleMip.mipopt(), "solves infeasible MIP to a solver status");
		check(!infeasibleMip.isPrimalFeas() && infeasibleMip.isProvenInfeasible(), "detects a proven infeasible MIP");

		const std::string conflictPath = writeFile(argv[1], "mosek_infeasible_kernel.lp", INFEASIBLE_KERNEL);
		MosekModel conflict;
		conflict.readModel(conflictPath);
		conflict.ub(0, 0.0);
		conflict.ub(1, 0.0);
		conflict.switchToLP();
		check(conflict.lpopt('D', false, true), "solves the infeasible LP to a solver status");
		check(!conflict.isPrimalFeas() && conflict.isProvenInfeasible(), "detects an infeasible LP kernel");
		boost::dynamic_bitset<> inactive(2, 3);
		std::vector<int> constraints, variables;
		conflict.findSetOfConflictingVariables(inactive, constraints, variables, true, 10.0);
		check(!variables.empty(), "kernel repair identifies a variable to activate");
		for (int variable : variables)
			check(variable == 0 || variable == 1, "kernel repair returns an inactive binary");

		std::cout << "MOSEK " << MosekModel::version() << ": " << (failures ? "FAILED" : "all checks passed") << '\n';
	}
	catch (const std::exception &error)
	{
		std::cerr << "MOSEK test error: " << error.what() << '\n';
		return 1;
	}
	return failures ? 1 : 0;
}
