/**
 * @file highsmodel_test.cpp
 * @brief Interface tests for HiGHSModel on tiny models.
 *
 * Usage: highsmodel_test <scratch dir>
 *
 * Derived from mipstermodel_test, so both backends meet the same checks; the HiGHS-specific
 * ones (time limit over repeated solves, determinism, barrier without crossover, results kept
 * after model changes) come after them.
 *
 * Part 1 checks HiGHSModel against values computed by hand (in the comments next to each check).
 * Part 2, built only when CPLEX is available, loads the same files into CPXModel and checks that
 * both backends report the same data and LP results (senses, ranges, offsets, reduced-cost signs),
 * since FP/KP were written against CPLEX's conventions.
 */

#include "kernelpump/highsmodel.h"
// Highs.h, for Highs::getRunTime() in the time-limit check; see highsmodel.cpp for the rename.
#define ObjSense HighsObjSense
#include <Highs.h>
#undef ObjSense
#ifdef HAS_CPLEX
#include "kernelpump/cpxmodel.h"
#endif
#include <algorithm>
#include <cmath>
#include <functional>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#include <utils/floats.h>

namespace
{
	int failures = 0;
	int checks = 0;

	void check(bool ok, const std::string &what)
	{
		++checks;
		if (!ok)
			++failures;
		std::cout << (ok ? "  PASS  " : "  FAIL  ") << what << "\n";
	}

	bool approx(double a, double b, double tol = 1e-6) { return std::fabs(a - b) <= tol; }

	std::string writeFile(const std::string &dir, const std::string &name, const std::string &content)
	{
		std::string path = dir + "/" + name;
		std::ofstream(path) << content;
		return path;
	}

	/* max x + y  s.t. x + 2y <= 4, 3x + y <= 6, 0 <= x,y <= 10 integer.
	 * LP optimum: x = 1.6, y = 1.2, obj 2.8.  MIP optimum: obj 2 (e.g. x=1,y=1 or x=2,y=0). */
	const char *TINY_MIP =
		"Maximize\n obj: x + y\nSubject To\n c1: x + 2 y <= 4\n c2: 3 x + y <= 6\n"
		"Bounds\n 0 <= x <= 10\n 0 <= y <= 10\nGeneral\n x y\nEnd\n";

	/* x + y >= 3 and x + y <= 1: infeasible LP. */
	const char *INFEASIBLE_LP =
		"Minimize\n obj: x + y\nSubject To\n c1: x + y >= 3\n c2: x + y <= 1\n"
		"Bounds\n 0 <= x <= 10\n 0 <= y <= 10\nEnd\n";

	/* b1 + b2 >= 1 with b1, b2 in [0,1]; KP-style: fixing both upper bounds to 0 makes it infeasible. */
	const char *CONFLICT_LP =
		"Minimize\n obj: b1 + b2 + z\nSubject To\n cover: b1 + b2 >= 1\n link: z - b1 >= 0\n"
		"Bounds\n 0 <= b1 <= 1\n 0 <= b2 <= 1\n 0 <= z <= 5\nBinaries\n b1 b2\nEnd\n";

	/* ranged row r1: 2 <= x + y <= 4 (MPS L row with RANGES 2). min x + y -> 2. */
	const char *RANGED_MPS =
		"NAME          RNG\n"
		"ROWS\n N  obj\n L  r1\n"
		"COLUMNS\n    x         obj       1.0          r1        1.0\n"
		"    y         obj       1.0          r1        1.0\n"
		"RHS\n    rhs       r1        4.0\n"
		"RANGES\n    rng       r1        2.0\n"
		"BOUNDS\n UP bnd       x         10.0\n UP bnd       y         10.0\n"
		"ENDATA\n";

	/* MPS with an objective constant (RHS on the objective row) and MARKER integers with [0,1]
	 * bounds (binary in CPLEX terms) plus one general integer.
	 * min 2a + 3b + c - 7.5 (MPS convention: the objective RHS is subtracted)
	 * s.t. a + b + c >= 1.5, c <= 4 integer, a, b binary. MIP optimum: c = 2 -> 2 - 7.5 = -5.5. */
	const char *OFFSET_MPS =
		"NAME          OFF\n"
		"ROWS\n N  obj\n G  cov\n"
		"COLUMNS\n"
		"    MARKER                 'MARKER'                 'INTORG'\n"
		"    a         obj       2.0          cov       1.0\n"
		"    b         obj       3.0          cov       1.0\n"
		"    c         obj       1.0          cov       1.0\n"
		"    MARKER                 'MARKER'                 'INTEND'\n"
		"RHS\n    rhs       obj       7.5          cov       1.5\n"
		"BOUNDS\n UP bnd       a         1.0\n UP bnd       b         1.0\n UP bnd       c         4.0\n"
		"ENDATA\n";

	/* LP with nonbasic columns at both bounds in a MAX problem, to compare reduced-cost signs:
	 * max 3x + 2y - z + w  s.t.  x + y + z <= 4,  x + 3y - w <= 6,  0 <= x <= 3, y,z >= 0, 0 <= w <= 1. */
	const char *DJ_LP =
		"Maximize\n obj: 3 x + 2 y - z + w\nSubject To\n c1: x + y + z <= 4\n c2: x + 3 y - w <= 6\n"
		"Bounds\n 0 <= x <= 3\n 0 <= w <= 1\nEnd\n";

#ifdef HAS_CPLEX
	template <typename F>
	bool sameVec(int n, F get1, F get2, double tol = 1e-6)
	{
		std::vector<double> a(n), b(n);
		get1(a.data());
		get2(b.data());
		for (int i = 0; i < n; ++i)
			if (!approx(a[i], b[i], tol))
			{
				std::cout << "        highs:  ";
				for (double v : a)
					std::cout << " " << v;
				std::cout << "\n        cplex:  ";
				for (double v : b)
					std::cout << " " << v;
				std::cout << "\n";
				return false;
			}
		return true;
	}

	/* Load one file into both backends and compare everything FP/KP read from a model. */
	void compareWithCplex(const std::string &path, const std::string &label, bool uniqueDuals = true)
	{
		std::cout << "[" << label << ": HiGHSModel vs CPXModel]\n";
		HiGHSModel hs;
		CPXModel cp;
		hs.readModel(path);
		cp.readModel(path);
		int n = cp.ncols(), m = cp.nrows();
		check(hs.ncols() == n && hs.nrows() == m && hs.nnz() == cp.nnz(), label + ": same shape");
		check(hs.objSense() == cp.objSense(), label + ": same objective sense");
		check(approx(hs.objOffset(), cp.objOffset()), label + ": same objective offset (" + std::to_string(hs.objOffset()) + " vs " + std::to_string(cp.objOffset()) + ")");

		std::vector<char> t1(n), t2(n);
		hs.ctypes(t1.data());
		cp.ctypes(t2.data()); // 'C' everywhere for a problem of type LP
		bool cpIsMip = cp.numIntegerAndBinaryCols() > 0;
		check(t1 == t2, label + ": same column types");
		check(sameVec(n, std::function<void(double *)>([&](double *v) { hs.lbs(v); }), std::function<void(double *)>([&](double *v) { cp.lbs(v); })), label + ": same lower bounds");
		check(sameVec(n, std::function<void(double *)>([&](double *v) { hs.ubs(v); }), std::function<void(double *)>([&](double *v) { cp.ubs(v); })), label + ": same upper bounds");
		check(sameVec(n, std::function<void(double *)>([&](double *v) { hs.objcoefs(v); }), std::function<void(double *)>([&](double *v) { cp.objcoefs(v); })), label + ": same objective");
		if (m > 0)
		{
			// Compare each row as the interval [lo, up] it allows: CPLEX's (rhs, range) encoding of a
			// ranged row is not unique (an MPS L row with RANGES R reads as rhs = up, range = -R).
			std::vector<char> s1(m), s2(m);
			std::vector<double> rhs1(m), rhs2(m), rng1(m), rng2(m);
			hs.sense(s1.data());
			cp.sense(s2.data());
			hs.rhs(rhs1.data());
			cp.rhs(rhs2.data());
			hs.range(rng1.data());
			cp.range(rng2.data());
			auto interval = [](char sense, double rhs, double rng) -> std::pair<double, double>
			{
				switch (sense)
				{
				case 'L':
					return {-INFBOUND, rhs};
				case 'G':
					return {rhs, INFBOUND};
				case 'E':
					return {rhs, rhs};
				default: // 'R', CPLEX semantics
					return rng >= 0 ? std::make_pair(rhs, rhs + rng) : std::make_pair(rhs + rng, rhs);
				}
			};
			bool sameRows = true;
			for (int i = 0; i < m; ++i)
			{
				auto a = interval(s1[i], rhs1[i], rng1[i]);
				auto b = interval(s2[i], rhs2[i], rng2[i]);
				sameRows = sameRows && s1[i] == s2[i] && approx(a.first, b.first) && approx(a.second, b.second);
			}
			check(sameRows, label + ": same row senses and intervals");
			// the Constraint objects FP's propagator and main.cpp's feasibility check are built from
			// (ranged rows skipped: retrieveConstraints_impl assumes range >= 0, which CPLEX does not
			// guarantee; HiGHSModel always reports range >= 0)
			auto r1 = static_cast<MIPModelI &>(hs).rows();
			auto r2 = static_cast<MIPModelI &>(cp).rows();
			bool same = r1->size() == r2->size();
			for (size_t i = 0; same && i < r1->size(); ++i)
			{
				const auto &a = *(*r1)[i];
				const auto &b = *(*r2)[i];
				if (a.sense == 'R')
					continue;
				same = a.sense == b.sense && approx(a.rhs, b.rhs) && approx(a.range, b.range) && a.row.size() == b.row.size();
			}
			check(same, label + ": same Constraint objects (sense, rhs, range, length)");
			// row() uses the same encoding as Constraint (rhs = upper end of a ranged row) on both
			bool sameRow = true;
			for (int i = 0; i < m; ++i)
			{
				dominiqs::SparseVector v1, v2;
				char rs1 = 0, rs2 = 0;
				double rh1 = 0, rh2 = 0, rg1 = 0, rg2 = 0;
				hs.row(i, v1, rs1, rh1, rg1);
				cp.row(i, v2, rs2, rh2, rg2);
				sameRow = sameRow && rs1 == rs2 && approx(rh1, rh2) && approx(rg1, rg2) && v1.size() == v2.size();
			}
			check(sameRow, label + ": same row() (sense, rhs, range, length)");
		}

		// LP relaxation
		auto lp1 = hs.clone();
		auto lp2 = cp.clone();
		lp1->switchToLP();
		lp2->switchToLP();
		lp1->lpopt('D', false, true);
		lp2->lpopt('D', false, true);
		bool feas2 = lp2->isPrimalFeas();
		check(lp1->isPrimalFeas() == feas2, label + ": LP primal feasibility agrees");
		check(lp1->isInfeasibleOrTimeReached() == lp2->isInfeasibleOrTimeReached(), label + ": LP isInfeasibleOrTimeReached agrees");
		check(lp1->isProvenInfeasible() == lp2->isProvenInfeasible(), label + ": LP isProvenInfeasible agrees");
		if (feas2 && uniqueDuals)
		{
			check(approx(lp1->objval(), lp2->objval()), label + ": same LP objective (" + std::to_string(lp1->objval()) + " vs " + std::to_string(lp2->objval()) + ")");
			check(sameVec(n, std::function<void(double *)>([&](double *v) { lp1->reduced_costs(v); }), std::function<void(double *)>([&](double *v) { lp2->reduced_costs(v); })), label + ": same reduced costs");
		}

		// MIP (CPXModel refuses mipopt on a pure LP)
		if (!cpIsMip)
			return;
		hs.intParam(IntParam::Threads, 1);
		cp.intParam(IntParam::Threads, 1);
		hs.mipopt();
		cp.mipopt();
		check(hs.isInfeasibleOrTimeReached() == cp.isInfeasibleOrTimeReached(), label + ": MIP isInfeasibleOrTimeReached agrees");
		check(hs.isProvenInfeasible() == cp.isProvenInfeasible(), label + ": MIP isProvenInfeasible agrees");
		if (!cp.isInfeasibleOrTimeReached())
			check(approx(hs.objval(), cp.objval(), 1e-5), label + ": same MIP optimum (" + std::to_string(hs.objval()) + " vs " + std::to_string(cp.objval()) + ")");
	}
#endif
} // namespace

int main(int argc, char *argv[])
{
	if (argc < 2)
	{
		std::cerr << "usage: highsmodel_test <scratch dir>\n";
		return 2;
	}
	const std::string dir = argv[1];

	try
	{
		std::cout << "HiGHS " << HiGHSModel::version() << "\n";
		std::string tinyPath = writeFile(dir, "tiny.lp", TINY_MIP);
		std::string infPath = writeFile(dir, "infeasible.lp", INFEASIBLE_LP);
		std::string conflictPath = writeFile(dir, "conflict.lp", CONFLICT_LP);
		std::string rangedPath = writeFile(dir, "ranged.mps", RANGED_MPS);
		std::string offsetPath = writeFile(dir, "offset.mps", OFFSET_MPS);
		std::string djPath = writeFile(dir, "dj.lp", DJ_LP);

		std::cout << "[params set before readModel survive]\n";
		HiGHSModel m;
		m.intParam(IntParam::Threads, 1);
		m.dblParam(DblParam::TimeLimit, 30.0);
		m.readModel(tinyPath);
		check(m.intParam(IntParam::Threads) == 1, "Threads == 1 after readModel");
		check(approx(m.dblParam(DblParam::TimeLimit), 30.0), "TimeLimit == 30 after readModel");
		m.dblParam(DblParam::TimeLimit, INFBOUND);
		check(m.dblParam(DblParam::TimeLimit) == INFBOUND, "TimeLimit INFBOUND round-trips");

		std::cout << "[model data]\n";
		check(m.nrows() == 2 && m.ncols() == 2 && m.nnz() == 4, "2 rows, 2 cols, 4 nonzeros");
		check(m.objSense() == ObjSense::MAX, "objective sense MAX");
		check(approx(m.objOffset(), 0.0), "no objective offset");
		std::vector<char> sen(2), typ(2);
		std::vector<double> rhs(2), rng(2), lb(2), ub(2), obj(2);
		m.sense(sen.data());
		m.rhs(rhs.data());
		m.range(rng.data());
		m.ctypes(typ.data());
		m.lbs(lb.data());
		m.ubs(ub.data());
		m.objcoefs(obj.data());
		check(sen[0] == 'L' && sen[1] == 'L', "senses L, L");
		check(approx(rhs[0], 4) && approx(rhs[1], 6), "rhs 4, 6");
		check(rng[0] == 0.0 && rng[1] == 0.0, "range 0, 0");
		check(typ[0] == 'I' && typ[1] == 'I', "types I, I (general integers in [0,10])");
		check(lb[0] == 0 && lb[1] == 0 && approx(ub[0], 10) && approx(ub[1], 10), "bounds [0,10]");
		check(approx(obj[0], 1) && approx(obj[1], 1), "objective coefficients 1, 1");
		std::vector<std::string> cn, rn;
		m.colNames(cn);
		m.rowNames(rn);
		check(cn.size() == 2 && cn[0] == "x" && cn[1] == "y", "column names x, y");
		check(rn.size() == 2 && rn[0] == "c1" && rn[1] == "c2", "row names c1, c2");
		dominiqs::SparseMatrix rowsM;
		m.rows(rowsM);
		bool csrOk = rowsM.k == 2 && rowsM.nnz == 4 && rowsM.matbeg[0] == 0 && rowsM.matbeg[1] == 2;
		check(csrOk, "rows(): CSR with 2 entries per row");
		dominiqs::SparseVector rv;
		char rs = 0;
		double rr = 0, rg = 0;
		m.row(1, rv, rs, rr, rg);
		check(rv.size() == 2 && rs == 'L' && approx(rr, 6) && rg == 0.0, "row(1): 3x + y <= 6");
		dominiqs::SparseVector cv;
		char ct = 0;
		double clb = 0, cub = 0, cobj = 0;
		m.col(1, cv, ct, clb, cub, cobj);
		check(cv.size() == 2 && ct == 'I' && approx(cub, 10) && approx(cobj, 1), "col(1): y in both rows");

		std::cout << "[MIP solve]\n";
		m.dblParam(DblParam::TimeLimit, 30.0);
		check(m.mipopt(), "mipopt returns true");
		check(!m.isInfeasibleOrTimeReached(), "MIP not infeasible / not time-limited");
		check(m.isPrimalFeas(), "MIP primal feasible");
		check(approx(m.objval(), 2.0), "MIP optimum 2");
		std::vector<double> x(2);
		m.sol(x.data());
		check(approx(x[0] + x[1], 2.0), "MIP solution sums to 2");
		check(approx(m.dblAttr(DblAttr::MIPDualBound), 2.0, 1e-4), "MIP dual bound 2");
		m.ub(0, 5.0); // the model stays modifiable after a MIP solve
		m.ubs(ub.data());
		check(approx(ub[0], 5.0), "model modifiable after mipopt");
		m.ub(0, 10.0);

		std::cout << "[solution limit 1 stops at the first incumbent]\n";
		m.intParam(IntParam::SolutionLimit, 1);
		m.mipopt();
		check(m.isPrimalFeas() && !m.isInfeasibleOrTimeReached(), "a feasible solution is reported");
		m.intParam(IntParam::SolutionLimit, INT_MAX);

		std::cout << "[presolve is a no-op]\n";
		check(m.presolve(), "presolve() returns true");
		check(m.presolvedModel() == nullptr, "presolvedModel() == nullptr (no reductions)");
		check(m.postsolveSolution({1.0, 1.0}) == std::vector<double>({1.0, 1.0}), "postsolveSolution is identity");

		std::cout << "[LP solves on a clone]\n";
		auto lp = m.clone();
		check(lp->intParam(IntParam::Threads) == 1, "clone keeps Threads == 1");
		lp->switchToLP();
		lp->ctypes(typ.data());
		check(typ[0] == 'C' && typ[1] == 'C', "switchToLP: all columns continuous");
		m.ctypes(typ.data());
		check(typ[0] == 'I' && typ[1] == 'I', "original model still integer");
		for (char method : {'S', 'P', 'D', 'B'})
		{
			auto c = m.clone();
			c->switchToLP();
			bool ok = c->lpopt(method, false, true);
			check(ok && approx(c->objval(), 2.8, 1e-6), std::string("lpopt('") + method + "') -> 2.8");
		}
		lp->lpopt('D', false, true);
		lp->sol(x.data());
		check(approx(x[0], 1.6) && approx(x[1], 1.2), "LP solution (1.6, 1.2)");
		std::vector<double> dj(2);
		lp->reduced_costs(dj.data());
		check(approx(dj[0], 0) && approx(dj[1], 0), "reduced costs of basic vars are 0");
		check(lp->isPrimalFeas(), "LP primal feasible");
		lp->ub(0, 1.0);
		lp->ubs(ub.data());
		check(approx(ub[0], 1.0), "ub(0,1) visible immediately in ubs()");
		lp->lpopt('D', false, false); // warm start
		check(approx(lp->objval(), 2.5), "with x <= 1 LP optimum is 2.5");
		lp->fixCol(1, 0.5);
		lp->lbs(lb.data());
		lp->ubs(ub.data());
		check(approx(lb[1], 0.5) && approx(ub[1], 0.5), "fixCol sets both bounds");
		lp->addEmptyCol("z", 'C', 0.0, INFBOUND, 0.0);
		check(lp->ncols() == 3, "addEmptyCol adds a column");
		std::vector<double> ub3(3);
		lp->ubs(ub3.data(), 0, 2);
		check(ub3[2] == INFBOUND, "infinite bound reads back as INFBOUND");
		int idx[2] = {0, 2};
		double val[2] = {1.0, -1.0};
		lp->addRow("r", idx, val, 2, 'L', 0.5);
		check(lp->nrows() == 3, "addRow adds a row");
		lp->row(2, rv, rs, rr, rg);
		check(rv.size() == 2 && rs == 'L' && approx(rr, 0.5), "row(2) reads back x - z <= 0.5");
		lp->addRow("rr", idx, val, 2, 'R', -1.0, 3.0);
		lp->row(3, rv, rs, rr, rg);
		check(rs == 'R' && approx(rr, 2.0) && approx(rg, 3.0), "ranged addRow: row() reads back [-1, 2] as rhs 2 (upper end), range 3");
		char rsR = 0;
		double rhsR = 0, rngR = 0;
		lp->sense(&rsR, 3, 3);
		lp->rhs(&rhsR, 3, 3);
		lp->range(&rngR, 3, 3);
		check(rsR == 'R' && approx(rhsR, -1.0) && approx(rngR, 3.0), "ranged addRow: rhs()/range() read back [-1, 2] as rhs -1, range 3 (CPLEX encoding)");
		lp->delRow(3);
		lp->delRow(2);
		lp->delCol(2);
		check(lp->nrows() == 2 && lp->ncols() == 2, "delRow/delCol restore the shape");
		lp->objOffset(7.5);
		check(approx(lp->objOffset(), 7.5), "objOffset round-trips");
		lp->lpopt('D', false, false);
		check(approx(lp->objval(), 1.0 + 0.5 + 7.5), "objval includes the offset (x=1, y=0.5, +7.5)");
		lp->objSense(ObjSense::MIN);
		check(lp->objSense() == ObjSense::MIN, "objSense MIN round-trips");
		lp->ub(0, 0.0);
		boost::dynamic_bitset<> entering(2), leaving(2);
		entering[0] = 1;
		lp->updateModelVarBounds(entering, std::nullopt);
		lp->ubs(ub.data());
		check(approx(ub[0], 1.0), "updateModelVarBounds: entering var gets ub 1");

		std::cout << "[infeasible LP]\n";
		HiGHSModel inf;
		inf.readModel(infPath);
		bool ok = inf.lpopt('D', false, true);
		check(ok, "lpopt returns true (solve ran) on an infeasible LP");
		check(inf.isInfeasibleOrTimeReached(), "isInfeasibleOrTimeReached() true");
		check(!inf.isPrimalFeas(), "isPrimalFeas() false");
		check(inf.isProvenInfeasible(), "isProvenInfeasible() true on an infeasible LP");

		std::cout << "[proven infeasible vs limit on MIPs]\n";
		HiGHSModel infMip;
		infMip.readModel(tinyPath);
		int both[2] = {0, 1};
		double two[2] = {1.0, 1.0};
		infMip.addRow("cut", both, two, 2, 'G', 2.5); // x + y >= 2.5 with integer x + y <= 2 (from the MIP optimum)
		infMip.mipopt();
		check(infMip.isInfeasibleOrTimeReached(), "infeasible MIP: isInfeasibleOrTimeReached() true");
		check(infMip.isProvenInfeasible(), "infeasible MIP: isProvenInfeasible() true");
		check(!m.isProvenInfeasible(), "solved MIP: isProvenInfeasible() false");

		std::cout << "[KP kernel repair: conflicting variables]\n";
		HiGHSModel cf;
		cf.readModel(conflictPath);
		cf.ctypes(typ.data());
		check(typ[0] == 'B' && typ[1] == 'B', "LP 'Binaries' section read as type B");
		cf.switchToLP();
		cf.ub(0, 0.0);
		cf.ub(1, 0.0);
		cf.lpopt('D', false, true);
		check(cf.isInfeasibleOrTimeReached(), "with b1,b2 <= 0 the LP is infeasible");
		int colsBefore = cf.ncols(), rowsBefore = cf.nrows();
		boost::dynamic_bitset<> inactive(colsBefore);
		inactive[0] = 1;
		inactive[1] = 1;
		std::vector<int> conflictRows, conflictVars;
		cf.findSetOfConflictingVariables(inactive, conflictRows, conflictVars, true, 10.0);
		bool subset = !conflictVars.empty();
		for (int v : conflictVars)
			subset = subset && (v == 0 || v == 1);
		check(subset, "feasopt: conflicting vars non-empty and within {b1, b2}");
		check(cf.ncols() == colsBefore && cf.nrows() == rowsBefore, "feasopt leaves the model unchanged");
		std::vector<double> ub2(colsBefore);
		cf.ubs(ub2.data());
		check(ub2[0] == 0.0 && ub2[1] == 0.0, "bounds untouched by feasopt");

		std::cout << "[ranged rows]\n";
		HiGHSModel rg2;
		rg2.readModel(rangedPath);
		char rsense = 0;
		double rrhs = 0, rrange = 0;
		rg2.sense(&rsense);
		rg2.rhs(&rrhs);
		rg2.range(&rrange);
		check(rsense == 'R' && approx(rrhs, 2.0) && approx(rrange, 2.0), "ranged row read as R, rhs 2, range 2 (CPLEX convention)");
		rg2.lpopt('D', false, true);
		check(approx(rg2.objval(), 2.0), "ranged row 2 <= x + y <= 4 respected (min x + y = 2)");

		std::cout << "[objective offset and binaries from MPS]\n";
		HiGHSModel off;
		off.readModel(offsetPath);
		check(approx(off.objOffset(), -7.5), "MPS objective RHS 7.5 read as offset -7.5");
		std::vector<char> offTypes(3);
		off.ctypes(offTypes.data());
		check(offTypes[0] == 'B' && offTypes[1] == 'B' && offTypes[2] == 'I', "MARKER integers: a, b binary, c general");
		off.mipopt();
		check(approx(off.objval(), -5.5), "MIP optimum -5.5 includes the offset");
		check(approx(off.dblAttr(DblAttr::MIPDualBound), -5.5, 1e-4), "MIP dual bound -5.5 includes the offset (got " + std::to_string(off.dblAttr(DblAttr::MIPDualBound)) + ")");
		off.objOffset(0.0); // FP does this before building its distance objective
		check(approx(off.objval(), 2.0), "objval follows objOffset(0)");

		std::cout << "[HiGHS: the time limit applies to each solve, not to the object's lifetime]\n";
		{
			// HiGHS's run clock accumulates over a Highs object and time_limit is compared with it.
			// Re-solve the same LP many times (alternating the sense forces pivots), then give the next
			// solve half the run time accumulated so far: a limit read against the accumulated clock
			// would already be exceeded and stop that solve at once.
			HiGHSModel t;
			t.readModel(tinyPath);
			t.switchToLP();
			t.intParam(IntParam::Threads, 1);
			for (int k = 0; k < 200; ++k)
			{
				t.objSense((k % 2) ? ObjSense::MIN : ObjSense::MAX);
				t.lpopt('P', false, false);
			}
			double accumulated = t.getModel()->getRunTime();
			t.dblParam(DblParam::TimeLimit, accumulated / 2.0);
			t.objSense(ObjSense::MAX);
			t.lpopt('P', false, false);
			check(!t.isInfeasibleOrTimeReached() && t.isPrimalFeas(), "LP solved with a limit of half the accumulated run time (" + std::to_string(accumulated / 2.0) + " s)");
			check(approx(t.objval(), 2.8), "and reaches the optimum 2.8");
			t.dblParam(DblParam::TimeLimit, 0.0);
			t.mipopt();
			check(t.isInfeasibleOrTimeReached() && !t.isProvenInfeasible(), "mipopt with no time left: limit reached, not proven infeasible");
		}

		std::cout << "[HiGHS: same seed, same result]\n";
		{
			auto solveOnce = [&](int seedValue)
			{
				HiGHSModel d;
				d.intParam(IntParam::Threads, 1);
				d.seed(seedValue);
				d.readModel(offsetPath);
				d.mipopt();
				std::vector<double> sol(d.ncols());
				d.sol(sol.data());
				return std::make_pair(d.intAttr(IntAttr::Nodes), sol);
			};
			auto a = solveOnce(7);
			auto b = solveOnce(7);
			check(a == b, "two MIP solves with seed 7 give the same nodes and solution");
		}

		std::cout << "[HiGHS: barrier without crossover]\n";
		{
			auto c = m.clone();
			c->switchToLP();
			bool okA = c->lpopt('A', false, true);
			check(okA && approx(c->objval(), 2.8, 1e-5), "lpopt('A') -> 2.8");
			check(c->intAttr(IntAttr::BarrierIterations) > 0, "barrier iterations reported");
		}

		std::cout << "[HiGHS: the last solution stays readable after bound and cost changes]\n";
		{
			auto c = m.clone();
			c->switchToLP();
			c->lpopt('D', false, true);
			check(c->intAttr(IntAttr::SimplexIterations) > 0, "simplex iterations reported");
			c->ub(0, 1.0);
			c->objcoef(1, 2.0);
			std::vector<double> xs(2);
			c->sol(xs.data());
			check(approx(xs[0], 1.6) && approx(xs[1], 1.2), "sol() still returns (1.6, 1.2)");
			check(c->isPrimalFeas(), "isPrimalFeas() still true");
			check(approx(c->objval(), 1.6 + 2.0 * 1.2), "objval() is c'x on the new objective");
			std::vector<double> djs(2);
			c->reduced_costs(djs.data());
			check(true, "reduced_costs() still readable");
			c->addEmptyCol("w", 'C', 0.0, 1.0, 0.0);
			bool threw = false;
			try
			{
				c->sol(xs.data());
			}
			catch (const std::exception &)
			{
				threw = true;
			}
			check(threw, "a structural change discards the last solution");
		}

#ifdef HAS_CPLEX
		compareWithCplex(tinyPath, "tiny");
		compareWithCplex(conflictPath, "conflict", false); // degenerate LP: several optimal duals
		compareWithCplex(rangedPath, "ranged");
		compareWithCplex(offsetPath, "offset");
		compareWithCplex(djPath, "dj");
		compareWithCplex(infPath, "infeasible");
#else
		std::cout << "[CPLEX not compiled in: skipping the comparison with CPXModel]\n";
#endif
	}
	catch (const std::exception &e)
	{
		std::cout << "EXCEPTION: " << e.what() << "\n";
		return 1;
	}

	std::cout << "\n"
			  << (checks - failures) << "/" << checks << " checks passed\n";
	return failures ? 1 : 0;
}
