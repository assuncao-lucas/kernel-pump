/**
 * @file mosekmodel.h
 * @brief Implementation of MIPModelI for MOSEK through the C API.
 *
 * MOSEK does not expose a crush/uncrush mapping for presolved models through this adapter, so
 * presolve() reports no reductions and callers operate on the original task. Binary columns are
 * represented as integer columns plus the mirrored type information used by Kernel Pump.
 */

#ifndef MOSEKMODEL_H
#define MOSEKMODEL_H

#include "mipmodel.h"
#include <climits>
#include <memory>
#include <mosek.h>
#include <string>
#include <vector>

using namespace dominiqs;

struct MosekParams
{
	int threads = 0;
	int solutionLimit = INT_MAX;
	int nodeLimit = INT_MAX;
	int iterLimit = INT_MAX;
	int presolve = 1;
	int feasOptMode = 0;
	int emphasis = 0;
	int seed = 0;
	bool logging = false;
	double timeLimit = INFBOUND;
	double feasibilityTolerance = 1e-7;
	double integralityTolerance = 1e-6;
	double pdlpTolerance = 1e-6;
	double pdlpToleranceDecreaseFactor = 1.0;
	double workMem = INFBOUND;
	int pdlpWarmStart = 0;
};

class MosekModel : public MIPModelI
{
public:
	MosekModel();
	~MosekModel() override;
	MosekModel(const MosekModel &) = delete;
	MosekModel &operator=(const MosekModel &) = delete;
	std::unique_ptr<MosekModel> clone() const { return std::unique_ptr<MosekModel>(this->clone_impl()); }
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
	void range(double *range, int first = 0, int last = -1) const override;
	void rhs(double *rhs, int first = 0, int last = -1) const override;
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
	void updateModelVarBounds(std::optional<boost::dynamic_bitset<>> vars_entering_problem,
						  std::optional<boost::dynamic_bitset<>> vars_leaving_problem) override;
	void findSetOfConflictingVariables(boost::dynamic_bitset<> inactive_binary_vars,
								   std::vector<int> &conflicting_constraints,
								   std::vector<int> &conflicting_vars, bool optimize_set,
								   double time_limit) override;
	bool isInfeasibleOrTimeReached() override;
	bool isProvenInfeasible() const override;
	MSKtask_t getTask() const { return task; }
	static std::string version();

private:
	MosekModel(MSKtask_t task, const MosekParams &params, const std::vector<char> &types,
			   const std::shared_ptr<MSKenv> &env);
	MosekModel *clone_impl() const override;
	MosekModel *presolvedmodel_impl() const override;

	enum class LastSolve
	{
		None,
		LP,
		MIP
	};

	struct SolveResult
	{
		int terminationCode = -1;
		int solutionStatus = 0;
		bool hasPoint = false;
		bool hasReducedCosts = false;
		double dualBound = 0.0;
		std::vector<double> x;
		std::vector<double> reducedCosts;
	};

	void applyParams() const;
	void invalidateSolution();
	void recordResult(LastSolve kind);
	int checkRange(int &first, int &last, int size) const;
	void setColType(int cidx, char type);
	void getVector(bool byRow, int index, dominiqs::SparseVector &vec) const;
	void getMatrix(bool byRow, dominiqs::SparseMatrix &matrix) const;
	static MSKint32t MSKAPI callback(MSKtask_t task, MSKuserhandle_t userHandle,
									 MSKcallbackcodee caller, const MSKrealt *douinf,
									 const MSKint32t *intinf, const MSKint64t *lintinf);

	std::shared_ptr<MSKenv> env;
	MSKtask_t task = nullptr;
	MosekParams params;
	std::vector<char> types;
	LastSolve lastSolve = LastSolve::None;
	SolveResult result;
	bool restoreSignalHandler = false;
	using SignalHandler = void (*)(int);
	SignalHandler previousHandler = nullptr;
};

#endif /* MOSEKMODEL_H */