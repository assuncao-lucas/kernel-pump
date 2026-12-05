/**
 * @file highsmodel.h
 * @brief Implementation of MIPModelI for HiGHS (https://highs.dev), through its C++ API.
 *
 * Design notes (docs/spec-highs-backend.md has the full mapping):
 *  - Highs.h declares a global `enum class ObjSense`, like mipmodel.h. This header only
 *    forward-declares class Highs; highsmodel.cpp renames HiGHS's enum while including Highs.h and
 *    reaches the two methods that take it (change/getObjectiveSense) through the C API.
 *  - Parameters live in this object (HiGHSParams) and are pushed into the Highs object right before
 *    every run(), so values set before readModel() (as main.cpp does) and clones keep them.
 *  - HiGHS's run clock accumulates over the lifetime of a Highs object and time_limit is compared
 *    with it, so every solve sets time_limit = elapsed run time + the requested limit.
 *  - Column types are mirrored here: HiGHS only knows continuous/integer, so an integer column with
 *    bounds [0,1] when it is read or added is reported as 'B' and keeps that type when KP moves its
 *    upper bound to 0. switchToLP() makes every column 'C', in HiGHS and in the mirror, as CPLEX's
 *    change of problem type does.
 *  - HiGHS drops its solution when the model changes, while FP/KP read the last solution after
 *    changing costs or bounds. The result of every solve is therefore copied here (SolveResult) and
 *    every query reads that copy; only structural changes (rows/columns) discard it. objval() is
 *    c'x + offset on the current objective, as in MipsterModel.
 *  - The code base uses INFBOUND (1e20) for infinity, HiGHS kHighsInf: values are translated at
 *    this class boundary.
 *  - LPs are solved in place, so HiGHS warm starts from the basis of the previous solve.
 *  - No MIP presolve with crush/uncrush (v1): presolve() reports no reductions and FP/KP run on
 *    the original model, as with GRBModel and MipsterModel.
 */

#ifndef HIGHSMODEL_H
#define HIGHSMODEL_H

#include "mipmodel.h"
#include <climits>
#include <memory>
#include <string>
#include <vector>

class Highs; // from Highs.h, included by highsmodel.cpp only (see the header note)

using namespace dominiqs;

struct HiGHSParams
{
	int threads = 0; // 0 = solver default
	int solutionLimit = INT_MAX;
	int nodeLimit = INT_MAX;
	int iterLimit = INT_MAX;
	int presolve = 1;
	int feasOptMode = 0; // CPLEX FeasOpt numbering; only MIN_SUM (0) is implemented
	int emphasis = 0;	 // 1 = feasibility: mip_heuristic_effort raised to 0.3
	int seed = 0;
	bool logging = false;
	double timeLimit = INFBOUND;
	double feasibilityTolerance = 1e-7; // HiGHS defaults (kept on purpose, see the spec)
	double integralityTolerance = 1e-6;
	double workMem = INFBOUND; // stored only
	int pdlpWarmStart = 0;	   // stored only
};

class HiGHSModel : public MIPModelI
{
public:
	HiGHSModel();
	~HiGHSModel() override;
	HiGHSModel(const HiGHSModel &) = delete;
	HiGHSModel &operator=(const HiGHSModel &) = delete;
	std::unique_ptr<HiGHSModel> clone() const { return std::unique_ptr<HiGHSModel>(this->clone_impl()); }
	/* Read/Write */
	void readModel(const std::string &filename) override;
	void writeModel(const std::string &filename, const std::string &format = "") const override;
	void writeSol(const std::string &filename) const override;
	/* Solve */
	bool lpopt(char method, bool decrease_tol, bool initial) override;
	int status() const override;
	bool mipopt() override;
	/* Presolve/postsolve */
	bool presolve() override;
	void postsolve() override;
	std::vector<double> postsolveSolution(const std::vector<double> &preX) const override;
	std::vector<double> presolveSolution(const std::vector<double> &origX) const override;
	/* Get solution */
	double objval() const override;
	void sol(double *x, int first = 0, int last = -1) const override;
	void reduced_costs(double *x, int first = 0, int last = -1) const override;
	bool isPrimalFeas() const override;
	/* Parameters */
	void handleCtrlC(bool flag) override;
	bool aborted() const override;
	void seed(int seed) override;
	void logging(bool log) override;
	int intParam(IntParam which) const override;
	void intParam(IntParam which, int value) override;
	double dblParam(DblParam which) const override;
	void dblParam(DblParam which, double value) override;
	int intAttr(IntAttr which) const override;
	double dblAttr(DblAttr which) const override;
	void terminationReason(std::string &reason) override;
	/* Access model data */
	int nrows() const override;
	int ncols() const override;
	int nnz() const override;
	double objOffset() const override;
	ObjSense objSense() const override;
	void lbs(double *lb, int first = 0, int last = -1) const override;
	void ubs(double *ub, int first = 0, int last = -1) const override;
	void objcoefs(double *obj, int first = 0, int last = -1) const override;
	void ctypes(char *ctype, int first = 0, int last = -1) const override;
	void sense(char *sense, int first = 0, int last = -1) const override;
	void rhs(double *rhs, int first = 0, int last = -1) const override;
	void range(double *range, int first = 0, int last = -1) const override;
	void row(int ridx, dominiqs::SparseVector &row, char &sense, double &rhs, double &rngval) const override;
	void rows(dominiqs::SparseMatrix &matrix) const override;
	void col(int cidx, dominiqs::SparseVector &col, char &type, double &lb, double &ub, double &obj) const override;
	void cols(dominiqs::SparseMatrix &matrix) const override;
	void colNames(std::vector<std::string> &names, int first = 0, int last = -1) const override;
	void rowNames(std::vector<std::string> &names, int first = 0, int last = -1) const override;
	/* Data modifications */
	void addEmptyCol(const std::string &name, char ctype, double lb, double ub, double obj) override;
	void addCol(const std::string &name, const int *idx, const double *val, int cnt, char ctype, double lb, double ub, double obj) override;
	void addRow(const std::string &name, const int *idx, const double *val, int cnt, char sense, double rhs, double rngval = 0.0) override;
	void delRow(int ridx) override;
	void delCol(int cidx) override;
	void delRows(int first, int last) override;
	void delCols(int first, int last) override;
	void objSense(ObjSense objsen) override;
	void objOffset(double val) override;
	void lb(int cidx, double val) override;
	void lbs(int cnt, const int *cols, const double *values) override;
	void ub(int cidx, double val) override;
	void ubs(int cnt, const int *cols, const double *values) override;
	void fixCol(int cidx, double val) override;
	void objcoef(int cidx, double val) override;
	void objcoefs(int cnt, const int *cols, const double *values) override;
	void ctype(int cidx, char val) override;
	void ctypes(int cnt, const int *cols, const char *values) override;
	void switchToLP() override;
	void switchToMIP() override;
	void updateModelVarBounds(std::optional<boost::dynamic_bitset<>> vars_entering_problem, std::optional<boost::dynamic_bitset<>> vars_leaving_problem) override;
	void findSetOfConflictingVariables(boost::dynamic_bitset<> inactive_binary_vars, std::vector<int> &conflicting_constraints, std::vector<int> &conflicting_vars, bool optimize_set, double time_limit) override;
	bool isInfeasibleOrTimeReached() override;
	bool isProvenInfeasible() const override;
	/* Access to the underlying HiGHS object */
	Highs *getModel() const { return highs.get(); }
	static std::string version();

private:
	HiGHSModel(std::unique_ptr<Highs> highs, const HiGHSParams &params, const std::vector<char> &types);
	HiGHSModel *clone_impl() const override;
	HiGHSModel *presolvedmodel_impl() const override;

	enum class LastSolve
	{
		None,
		LP,
		MIP
	};

	/* helpers */
	void applyParams();
	void installCallback();
	void invalidateSolution(); // called by every modification: the last solve no longer describes the model
	int checkRange(int &first, int &last, int size) const;
	void setColType(int cidx, char type);
	void getVector(bool byRow, int index, dominiqs::SparseVector &vec) const;
	void getMatrix(bool byRow, dominiqs::SparseMatrix &matrix) const;
	void recordResult(LastSolve kind); // copies the outcome of the run() that just returned

	/* Outcome of the last solve, kept across later bound/objective changes (see the header note). */
	struct SolveResult
	{
		int modelStatus = 0;	// HighsModelStatus, as an int (kNotset = 0)
		int primalStatus = 0;	// HiGHS SolutionStatus: 0 none, 1 infeasible, 2 feasible
		bool hasPoint = false;	// x holds a primal point
		bool hasDuals = false;	// dj holds reduced costs
		std::vector<double> x;	// column values
		std::vector<double> dj; // reduced costs
		int simplexIterations = 0;
		int ipmIterations = 0;
		int pdlpIterations = 0;
		long long nodes = 0;
		double mipDualBound = 0.0;
	};

private:
	std::unique_ptr<Highs> highs;
	HiGHSParams params;
	std::vector<char> types; // 'C', 'I' or 'B' per column (see the header note)
	LastSolve lastSolve = LastSolve::None;
	SolveResult result;
	bool restoreSignalHandler = false;
	using SignalHandler = void (*)(int);
	SignalHandler previousHandler = nullptr;
};

#endif /* HIGHSMODEL_H */
