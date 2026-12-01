/**
 * @file mipstermodel.h
 * @brief Implementation of MIPModelI for MIPster (CBC's C API, Cbc_C_Interface.h)
 *
 * MIPster (https://h-g-s.github.io/mipster/) is a CBC fork; only its C API is used, so the official
 * MinGW-built Windows binaries link into the MSVC build. Design notes:
 *  - Cbc_C_Interface.h declares C enums named DblParam/IntParam that clash with the ones in
 *    mipmodel.h, so this header only forward-declares Cbc_Model; the .cpp includes the C API
 *    inside a namespace.
 *  - Parameters live in this object (MipsterParams) and are pushed into the Cbc_Model right before
 *    every solve, so values set before readModel() (as main.cpp does) and clones keep them.
 *  - LPs are solved in place with Cbc_resolve (warm start from the current basis).
 *  - The C API forbids modifying a model after Cbc_solve() (MIP), so mipopt() solves a clone and
 *    keeps it only to answer queries about that solve.
 *  - The C API has no objective offset accessor: the offset of the file read (e.g. an MPS RHS on
 *    the objective row) is probed once in readModel() and then tracked here; objval() is c'x + offset.
 *  - Column types are mirrored here: an integer column with bounds [0,1] when it is read or added
 *    is reported as 'B' (CBC only knows integer/continuous), and keeps that type when KP moves its
 *    upper bound to 0.
 *  - The code base uses INFBOUND (1e20) for infinity, CBC uses COIN_DBL_MAX: values are translated
 *    at this class boundary.
 *  - No MIP presolve with crush/uncrush in the C API: presolve() reports no reductions and FP/KP
 *    run on the original model (as GRBModel does).
 */

#ifndef MIPSTERMODEL_H
#define MIPSTERMODEL_H

#include "mipmodel.h"
#include <climits>
#include <memory>
#include <string>
#include <vector>

namespace cbc
{
	struct Cbc_Model; // from Cbc_C_Interface.h, which mipstermodel.cpp includes inside namespace cbc
}

using namespace dominiqs;

struct MipsterParams
{
	int threads = 0; // 0 = solver default
	int solutionLimit = INT_MAX;
	int nodeLimit = INT_MAX;
	int iterLimit = INT_MAX;
	int presolve = 1;
	int feasOptMode = 0; // CPLEX FeasOpt numbering; only MIN_SUM (0) is implemented
	int emphasis = 0;	 // stored only: CBC has no feasibility emphasis switch
	int seed = 1;
	bool logging = false;
	double timeLimit = INFBOUND;
	double feasibilityTolerance = 1e-6; // CBC defaults
	double integralityTolerance = 1e-6;
	double workMem = INFBOUND; // stored only
};

class MipsterModel : public MIPModelI
{
public:
	MipsterModel();
	~MipsterModel() override;
	MipsterModel(const MipsterModel &) = delete;
	MipsterModel &operator=(const MipsterModel &) = delete;
	std::unique_ptr<MipsterModel> clone() const { return std::unique_ptr<MipsterModel>(this->clone_impl()); }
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
	/* Access to the underlying CBC model (modifiable only while no MIP solve is pending) */
	cbc::Cbc_Model *getModel() const { return model; }
	static std::string version();

private:
	MipsterModel(cbc::Cbc_Model *model, const MipsterParams &params, const std::vector<char> &types, double offset, double solverOffset);
	MipsterModel *clone_impl() const override;
	MipsterModel *presolvedmodel_impl() const override;

	enum class LastSolve
	{
		None,
		LP,
		MIP
	};

	/* helpers */
	void applyParams(cbc::Cbc_Model *target) const;
	void invalidateSolution(); // called by every modification: the last solve no longer describes the model
	int checkRange(int &first, int &last, int size) const;
	void setColType(int cidx, char type);
	void getVector(bool byRow, int index, dominiqs::SparseVector &vec) const;
	void getMatrix(bool byRow, dominiqs::SparseMatrix &matrix) const;
	double maxViolation(const double *x) const; // max bound/row violation of x on this model
	double probeObjOffset() const;

private:
	cbc::Cbc_Model *model = nullptr; // owned; never passed to Cbc_solve
	cbc::Cbc_Model *mipModel = nullptr; // owned; the clone solved by the last mipopt()
	MipsterParams params;
	std::vector<char> types; // 'C', 'I' or 'B' per column (see the header note)
	double offset = 0.0;	   // objective offset as seen by the caller (objOffset())
	double solverOffset = 0.0; // constant CBC itself adds to the objective values it reports
	LastSolve lastSolve = LastSolve::None;
	int lastStatus = -1;			 // Cbc_resolve code for LPs, Cbc_status for MIPs
	std::vector<double> mipSol;		 // best MIP solution of the last mipopt(), empty if none
	bool restoreSignalHandler = false;
	using SignalHandler = void (*)(int);
	SignalHandler previousHandler = nullptr;
};

#endif /* MIPSTERMODEL_H */
