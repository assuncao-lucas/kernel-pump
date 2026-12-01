/**
 * @file mipstermodel.cpp
 * @brief Implementation of MIPModelI for MIPster (CBC's C API)
 *
 * See include/kernelpump/mipstermodel.h for the design notes.
 */

#include "kernelpump/mipstermodel.h"

#include <signal.h>
#include <stddef.h>
#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <cctype>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <fmt/format.h>
#include <utils/consolelog.h>
#include <utils/floats.h>

// Cbc_C_Interface.h declares C enums named DblParam and IntParam, which clash with the enum classes
// of mipmodel.h: include it inside a namespace. Its own includes are pulled in first, outside the
// namespace, so that their include guards keep them out of it. The functions keep C linkage.
#include <CbcConfig.h>
#include <CoinTypes.h>
namespace cbc
{
#include <Cbc_C_Interface.h>
}

using namespace cbc;

namespace
{
	volatile sig_atomic_t MipsterModel_UserBreak = 0;

	void userSignalBreak(int)
	{
		// The C API cannot interrupt a running solve: the flag is polled by FP/KP between LP solves.
		MipsterModel_UserBreak = 1;
	}

	constexpr double CBC_INF = DBL_MAX; // COIN_DBL_MAX

	/* Infinity translation: the code base uses INFBOUND (1e20), CBC COIN_DBL_MAX. */
	inline double toCbc(double v)
	{
		if (v >= INFBOUND)
			return CBC_INF;
		if (v <= -INFBOUND)
			return -CBC_INF;
		return v;
	}

	inline double fromCbc(double v)
	{
		if (v >= INFBOUND)
			return INFBOUND;
		if (v <= -INFBOUND)
			return -INFBOUND;
		return v;
	}

	/* Row in CPLEX terms from CBC's [lo, up] form: a ranged row is lo <= a'x <= lo + range. */
	inline void rowFromBounds(double lo, double up, char &sense, double &rhs, double &range)
	{
		bool noLo = (lo <= -INFBOUND);
		bool noUp = (up >= INFBOUND);
		range = 0.0;
		if (noLo && noUp)
		{
			sense = 'N';
			rhs = 0.0;
		}
		else if (noLo)
		{
			sense = 'L';
			rhs = up;
		}
		else if (noUp)
		{
			sense = 'G';
			rhs = lo;
		}
		else if (lo == up)
		{
			sense = 'E';
			rhs = lo;
		}
		else
		{
			sense = 'R';
			rhs = lo;
			range = up - lo;
		}
	}

	inline bool endsWith(const std::string &s, const std::string &suffix)
	{
		return s.size() >= suffix.size() && std::equal(suffix.rbegin(), suffix.rend(), s.rbegin());
	}

	inline bool isLpFile(const std::string &filename)
	{
		std::string lower = filename;
		std::transform(lower.begin(), lower.end(), lower.begin(), [](unsigned char c)
					   { return static_cast<char>(std::tolower(c)); });
		return endsWith(lower, ".lp") || endsWith(lower, ".lp.gz") || endsWith(lower, ".lp.bz2");
	}

	Cbc_Model *newQuietModel()
	{
		Cbc_Model *m = Cbc_newModel();
		if (!m)
			throw std::runtime_error("MIPster: Cbc_newModel failed");
		Cbc_setLogLevel(m, 0);
		return m;
	}
} // namespace

std::string MipsterModel::version()
{
	const char *v = Cbc_getVersion();
	return v ? v : "unknown";
}

MipsterModel::MipsterModel() : model(newQuietModel())
{
}

MipsterModel::MipsterModel(Cbc_Model *_model, const MipsterParams &_params, const std::vector<char> &_types, double _offset, double _solverOffset)
	: model(_model), params(_params), types(_types), offset(_offset), solverOffset(_solverOffset)
{
	DOMINIQS_ASSERT(model);
}

MipsterModel::~MipsterModel()
{
	if (restoreSignalHandler)
		handleCtrlC(false);
	if (mipModel)
		Cbc_deleteModel(mipModel);
	if (model)
		Cbc_deleteModel(model);
}

/* Helpers */
int MipsterModel::checkRange(int &first, int &last, int size) const
{
	DOMINIQS_ASSERT((first >= 0) && (first < size));
	if (last == -1)
		last = size - 1;
	DOMINIQS_ASSERT((last >= 0) && (last < size));
	DOMINIQS_ASSERT(first <= last);
	return last - first + 1;
}

void MipsterModel::invalidateSolution()
{
	// Only structural changes (rows/columns added or removed, a new model read) come here. Bound and
	// objective changes keep the last solution queryable, as CBC itself does.
	lastSolve = LastSolve::None;
	lastStatus = -1;
	mipSol.clear();
	if (mipModel)
	{
		Cbc_deleteModel(mipModel);
		mipModel = nullptr;
	}
}

void MipsterModel::applyParams(Cbc_Model *target) const
{
	Cbc_setLogLevel(target, params.logging ? 1 : 0);
	Cbc_setMaximumSeconds(target, params.timeLimit >= INFBOUND ? CBC_INF : std::max(params.timeLimit, 0.0));
	Cbc_setMaximumSolutions(target, params.solutionLimit);
	Cbc_setMaximumNodes(target, params.nodeLimit);
	Cbc_setMaximumIterations(target, params.iterLimit);
	Cbc_setPrimalTolerance(target, params.feasibilityTolerance);
	Cbc_setDblParam(target, DBL_PARAM_INT_TOL, params.integralityTolerance);
	Cbc_setIntParam(target, INT_PARAM_THREADS, params.threads > 0 ? params.threads : -1);
	Cbc_setIntParam(target, INT_PARAM_RANDOM_SEED, params.seed);
	Cbc_setIntParam(target, INT_PARAM_ELAPSED_TIME, 1); // wall clock, like the rest of the code base
	// only read by Cbc_solve (MIP); LP solves through Cbc_resolve never presolve
	Cbc_setParam(target, "presolve", params.presolve ? "on" : "off");
	Cbc_setParam(target, "preprocess", params.presolve ? "sos" : "off");
}

void MipsterModel::setColType(int cidx, char type)
{
	DOMINIQS_ASSERT((type == 'B') || (type == 'I') || (type == 'C'));
	if (type == 'C')
		Cbc_setContinuous(model, cidx);
	else
		Cbc_setInteger(model, cidx);
	types[cidx] = type;
}

void MipsterModel::getVector(bool byRow, int index, dominiqs::SparseVector &vec) const
{
	int nz = byRow ? Cbc_getRowNz(model, index) : Cbc_getColNz(model, index);
	if (nz <= 0)
	{
		vec.clear();
		return;
	}
	const int *ind = byRow ? Cbc_getRowIndices(model, index) : Cbc_getColIndices(model, index);
	const double *val = byRow ? Cbc_getRowCoeffs(model, index) : Cbc_getColCoeffs(model, index);
	vec.resize(nz);
	std::copy(ind, ind + nz, vec.idx());
	std::copy(val, val + nz, vec.coef());
}

void MipsterModel::getMatrix(bool byRow, dominiqs::SparseMatrix &matrix) const
{
	int len = byRow ? nrows() : ncols();
	matrix.k = len;
	matrix.matbeg.assign(len, 0);
	matrix.matind.clear();
	matrix.matval.clear();
	matrix.matind.reserve(nnz());
	matrix.matval.reserve(nnz());
	for (int i = 0; i < len; ++i)
	{
		matrix.matbeg[i] = static_cast<int>(matrix.matind.size());
		int nz = byRow ? Cbc_getRowNz(model, i) : Cbc_getColNz(model, i);
		if (nz <= 0)
			continue;
		const int *ind = byRow ? Cbc_getRowIndices(model, i) : Cbc_getColIndices(model, i);
		const double *val = byRow ? Cbc_getRowCoeffs(model, i) : Cbc_getColCoeffs(model, i);
		matrix.matind.insert(matrix.matind.end(), ind, ind + nz);
		matrix.matval.insert(matrix.matval.end(), val, val + nz);
	}
	matrix.nnz = static_cast<int>(matrix.matind.size());
}

double MipsterModel::maxViolation(const double *x) const
{
	if (!x)
		return INFBOUND;
	int n = ncols();
	int m = nrows();
	const double *clb = Cbc_getColLower(model);
	const double *cub = Cbc_getColUpper(model);
	double viol = 0.0;
	for (int j = 0; j < n; ++j)
		viol = std::max({viol, clb[j] - x[j], x[j] - cub[j]});
	if (m > 0)
	{
		const double *act = Cbc_getRowActivity(model);
		if (!act)
			return INFBOUND;
		const double *rlb = Cbc_getRowLower(model);
		const double *rub = Cbc_getRowUpper(model);
		for (int i = 0; i < m; ++i)
			viol = std::max({viol, rlb[i] - act[i], act[i] - rub[i]});
	}
	return viol;
}

double MipsterModel::probeObjOffset() const
{
	// The C API does not expose the objective constant read from the file. Evaluate the objective
	// CBC reports at x = 0 on a copy without rows: that value is exactly the constant.
	if (ncols() == 0)
		return 0.0;
	Cbc_Model *probe = Cbc_clone(model);
	if (!probe)
		throw std::runtime_error("MIPster: Cbc_clone failed");
	int m = Cbc_getNumRows(probe);
	if (m > 0)
	{
		std::vector<int> all(m);
		for (int i = 0; i < m; ++i)
			all[i] = i;
		Cbc_deleteRows(probe, m, all.data());
	}
	int n = Cbc_getNumCols(probe);
	for (int j = 0; j < n; ++j)
	{
		Cbc_setColLower(probe, j, 0.0);
		Cbc_setColUpper(probe, j, 0.0);
	}
	Cbc_setLogLevel(probe, 0);
	int st = Cbc_resolve(probe);
	double value = (st == 0) ? Cbc_getObjValue(probe) : 0.0;
	Cbc_deleteModel(probe);
	if (st != 0)
		consoleWarn("MIPster: could not determine the objective offset of the model; assuming 0");
	return value;
}

/* Read/Write */
void MipsterModel::readModel(const std::string &filename)
{
	Cbc_Model *loaded = newQuietModel();
	int status = isLpFile(filename) ? Cbc_readLp(loaded, filename.c_str()) : Cbc_readMps(loaded, filename.c_str());
	if (status != 0)
	{
		Cbc_deleteModel(loaded);
		throw std::runtime_error(fmt::format("MIPster: error {} reading {}", status, filename));
	}
	invalidateSolution();
	if (model)
		Cbc_deleteModel(model);
	model = loaded;
	constraints = nullptr; // cached data of the previous model, if any
	dependency = nullptr;

	int n = ncols();
	types.assign(n, 'C');
	const double *clb = Cbc_getColLower(model);
	const double *cub = Cbc_getColUpper(model);
	for (int j = 0; j < n; ++j)
		if (Cbc_isInteger(model, j))
			types[j] = (clb[j] == 0.0 && cub[j] == 1.0) ? 'B' : 'I';

	solverOffset = probeObjOffset();
	offset = solverOffset;
}

void MipsterModel::writeModel(const std::string &filename, const std::string &format) const
{
	std::string target = format.empty() ? filename : filename + "." + format;
	std::string fmtName = format.empty() ? target.substr(target.find_last_of('.') + 1) : format;
	std::transform(fmtName.begin(), fmtName.end(), fmtName.begin(), [](unsigned char c)
				   { return static_cast<char>(std::tolower(c)); });
	if (fmtName == "lp")
		Cbc_writeLp(model, target.c_str());
	else
		Cbc_writeMps(model, target.c_str());
	if (offset != solverOffset)
		consoleWarn("MIPster: written model carries the file's objective offset {}, not the current one {}", solverOffset, offset);
}

void MipsterModel::writeSol(const std::string &filename) const
{
	// No solution writer in the C API: write "name value" lines.
	int n = ncols();
	std::vector<double> x(n);
	sol(x.data());
	std::vector<std::string> names;
	colNames(names);
	FILE *f = std::fopen(filename.c_str(), "w");
	if (!f)
		throw std::runtime_error(fmt::format("MIPster: cannot write {}", filename));
	std::fprintf(f, "# objective %.15g\n", objval());
	for (int j = 0; j < n; ++j)
		std::fprintf(f, "%s %.15g\n", names[j].c_str(), x[j]);
	std::fclose(f);
}

int MipsterModel::status() const
{
	return lastStatus;
}

/* Solve */
bool MipsterModel::lpopt(char method, bool decrease_tol, bool initial)
{
	// Like CPXModel: never throw on solve failures, subproblems may well be infeasible.
	// decrease_tol and initial are ignored, as in CPXModel.
	DOMINIQS_ASSERT(model);
	switch (method)
	{
	case 'S': // automatic
		Cbc_setLPmethod(model, LPM_Auto);
		break;
	case 'P':
		Cbc_setLPmethod(model, LPM_Primal);
		break;
	case 'D':
		Cbc_setLPmethod(model, LPM_Dual);
		break;
	case 'B':
		Cbc_setLPmethod(model, LPM_Barrier);
		break;
	case 'A': // barrier without crossover (counterpart of CPX_NONBASIC_SOLN)
		Cbc_setLPmethod(model, LPM_BarrierNoCross);
		break;
	default:
		throw std::runtime_error("Unexpected method for lpopt");
	}
	// Cbc_resolve warm starts from the current basis when there is one (the method then only
	// matters for the first solve), and, unlike Cbc_solveLinearProgram, never calls abort() on
	// numerical trouble.
	applyParams(model);
	lastStatus = Cbc_resolve(model);
	lastSolve = LastSolve::LP;
	return lastStatus >= 0;
}

bool MipsterModel::isInfeasibleOrTimeReached()
{
	switch (lastSolve)
	{
	case LastSolve::LP:
		// infeasible, or stopped by the time/iteration limit (CBC does not tell the two apart)
		return lastStatus == 2 || lastStatus == 1;
	case LastSolve::MIP:
		return mipSol.empty();
	default:
		return false;
	}
}

/* Proven infeasible, as opposed to stopped by a limit; see MIPModelI::isProvenInfeasible. */
bool MipsterModel::isProvenInfeasible() const
{
	switch (lastSolve)
	{
	case LastSolve::LP:
		return lastStatus == 2;
	case LastSolve::MIP:
		// CBC also reports "infeasible" when nothing beats a cutoff; no cutoff is ever set here.
		return mipModel && mipSol.empty() && Cbc_isProvenInfeasible(mipModel);
	default:
		return false;
	}
}

bool MipsterModel::mipopt()
{
	DOMINIQS_ASSERT(model);
	// The C API does not allow touching a model after Cbc_solve(): solve a clone.
	invalidateSolution();
	mipModel = Cbc_clone(model);
	if (!mipModel)
		throw std::runtime_error("MIPster: Cbc_clone failed");
	applyParams(mipModel);
	if (params.timeLimit > 0.0)
		lastStatus = Cbc_solve(mipModel);
	else
		lastStatus = 1; // stopped: no time left
	lastSolve = LastSolve::MIP;
	const double *best = (params.timeLimit > 0.0) ? Cbc_bestSolution(mipModel) : nullptr;
	if (best)
		mipSol.assign(best, best + ncols());
	return true;
}

/* Presolve/postsolve: no crush/uncrush in the C API, see header. */
bool MipsterModel::presolve()
{
	static bool warned = false;
	if (!warned)
	{
		consoleWarn("MIPster: MIP presolve is not supported (no uncrush in the C API); running on the original model");
		warned = true;
	}
	return true;
}

void MipsterModel::postsolve()
{
	// no-op
}

std::vector<double> MipsterModel::postsolveSolution(const std::vector<double> &preX) const
{
	return preX; // no presolve, solution spaces coincide
}

std::vector<double> MipsterModel::presolveSolution(const std::vector<double> &origX) const
{
	return origX;
}

/* Get solution */
double MipsterModel::objval() const
{
	int n = ncols();
	const double *x = nullptr;
	if (lastSolve == LastSolve::LP)
		x = Cbc_getColSolution(model);
	else if (lastSolve == LastSolve::MIP && !mipSol.empty())
		x = mipSol.data();
	if (!x)
		throw std::runtime_error("MIPster: no solution available");
	// c'x plus the caller's offset: CBC's own value would carry the file's offset instead.
	const double *c = Cbc_getObjCoefficients(model);
	double value = offset;
	for (int j = 0; j < n; ++j)
		value += c[j] * x[j];
	return value;
}

void MipsterModel::sol(double *x, int first, int last) const
{
	int count = checkRange(first, last, ncols());
	const double *src = nullptr;
	if (lastSolve == LastSolve::LP)
		src = Cbc_getColSolution(model);
	else if (lastSolve == LastSolve::MIP && !mipSol.empty())
		src = mipSol.data();
	if (!src)
		throw std::runtime_error("MIPster: no solution available");
	std::copy(src + first, src + first + count, x);
}

void MipsterModel::reduced_costs(double *x, int first, int last) const
{
	int count = checkRange(first, last, ncols());
	if (lastSolve != LastSolve::LP)
		throw std::runtime_error("MIPster: reduced costs are only available after an LP solve");
	const double *dj = Cbc_getReducedCost(model);
	std::copy(dj + first, dj + first + count, x);
}

bool MipsterModel::isPrimalFeas() const
{
	switch (lastSolve)
	{
	case LastSolve::LP:
		if (lastStatus == 0)
			return true;
		if (lastStatus == 1) // stopped early: check the current point
			return maxViolation(Cbc_getColSolution(model)) <= params.feasibilityTolerance;
		return false;
	case LastSolve::MIP:
		return !mipSol.empty();
	default:
		return false;
	}
}

/* Parameters */
void MipsterModel::handleCtrlC(bool flag)
{
	if (flag)
	{
		MipsterModel_UserBreak = 0;
		previousHandler = ::signal(SIGINT, userSignalBreak);
		restoreSignalHandler = true;
	}
	else if (restoreSignalHandler)
	{
		::signal(SIGINT, previousHandler);
		restoreSignalHandler = false;
	}
}

bool MipsterModel::aborted() const
{
	return MipsterModel_UserBreak;
}

void MipsterModel::seed(int seed)
{
	params.seed = seed;
}

void MipsterModel::logging(bool log)
{
	params.logging = log;
}

int MipsterModel::intParam(::IntParam which) const
{
	switch (which)
	{
	case ::IntParam::Threads:
		return params.threads;
	case ::IntParam::SolutionLimit:
		return params.solutionLimit;
	case ::IntParam::NodeLimit:
		return params.nodeLimit;
	case ::IntParam::IterLimit:
		return params.iterLimit;
	case ::IntParam::PdlpWarmStart:
		return 0;
	case ::IntParam::Presolve:
		return params.presolve;
	case ::IntParam::FeasOptMode:
		return params.feasOptMode;
	case ::IntParam::Emphasis:
		return params.emphasis;
	default:
		throw std::runtime_error("Unknown integer parameter");
	}
}

void MipsterModel::intParam(::IntParam which, int value)
{
	switch (which)
	{
	case ::IntParam::Threads:
		params.threads = value;
		break;
	case ::IntParam::SolutionLimit:
		params.solutionLimit = value;
		break;
	case ::IntParam::NodeLimit:
		params.nodeLimit = value;
		break;
	case ::IntParam::IterLimit:
		params.iterLimit = value;
		break;
	case ::IntParam::PdlpWarmStart:
		break;
	case ::IntParam::Presolve:
		params.presolve = value ? 1 : 0;
		break;
	case ::IntParam::FeasOptMode:
		params.feasOptMode = value;
		break;
	case ::IntParam::Emphasis:
		params.emphasis = value;
		break;
	default:
		throw std::runtime_error("Unknown integer parameter");
	}
}

double MipsterModel::dblParam(::DblParam which) const
{
	switch (which)
	{
	case ::DblParam::TimeLimit:
		return params.timeLimit;
	case ::DblParam::FeasibilityTolerance:
		return params.feasibilityTolerance;
	case ::DblParam::IntegralityTolerance:
		return params.integralityTolerance;
	case ::DblParam::WorkMem:
		return params.workMem;
	default:
		throw std::runtime_error("Unknown double parameter");
	}
}

void MipsterModel::dblParam(::DblParam which, double value)
{
	switch (which)
	{
	case ::DblParam::TimeLimit:
		params.timeLimit = fromCbc(value);
		break;
	case ::DblParam::FeasibilityTolerance:
		params.feasibilityTolerance = value;
		break;
	case ::DblParam::IntegralityTolerance:
		params.integralityTolerance = value;
		break;
	case ::DblParam::WorkMem:
		params.workMem = value;
		break;
	default:
		throw std::runtime_error("Unknown double parameter");
	}
}

int MipsterModel::intAttr(IntAttr which) const
{
	switch (which)
	{
	case IntAttr::Nodes:
		return (lastSolve == LastSolve::MIP && mipModel) ? Cbc_getNodeCount(mipModel) : 0;
	case IntAttr::NodesLeft: // not exposed by the C API
		return 0;
	case IntAttr::SimplexIterations:
		// The C API only counts MIP iterations; LP iteration counts are not exposed.
		return (lastSolve == LastSolve::MIP && mipModel) ? Cbc_getIterationCount(mipModel) : 0;
	case IntAttr::BarrierIterations:
	case IntAttr::PDLPIterations:
		return 0;
	default:
		throw std::runtime_error("Unknown integer attribute");
	}
}

double MipsterModel::dblAttr(DblAttr which) const
{
	switch (which)
	{
	case DblAttr::MIPDualBound:
	{
		if (lastSolve != LastSolve::MIP || !mipModel)
			throw std::runtime_error("MIPster: no MIP solve to take a dual bound from");
		// Unlike its LP objective values, CBC's MIP bound leaves the file's objective offset out.
		double bound = Cbc_getBestPossibleObjValue(mipModel);
		if (std::fabs(bound) >= INFBOUND)
			return fromCbc(bound);
		return bound + offset;
	}
	default:
		throw std::runtime_error("Unknown double attribute");
	}
}

void MipsterModel::terminationReason(std::string &reason)
{
	if (lastSolve == LastSolve::LP)
	{
		static const char *lpReasons[] = {"optimal", "stopped on time/iteration limit", "infeasible", "unbounded"};
		reason = (lastStatus >= 0 && lastStatus <= 3) ? lpReasons[lastStatus] : "error";
	}
	else if (lastSolve == LastSolve::MIP && mipModel)
	{
		static const char *mipReasons[] = {"search completed with solution", "infeasible (or worse than cutoff)", "stopped on gap",
										   "stopped on nodes", "stopped on time", "stopped on user event", "stopped on solutions",
										   "relaxation unbounded", "stopped on iteration limit"};
		int sec = Cbc_secondaryStatus(mipModel);
		reason = (sec >= 0 && sec <= 8) ? mipReasons[sec] : fmt::format("status {}", lastStatus);
	}
	else
		reason = "-";
}

/* Access model data */
int MipsterModel::nrows() const
{
	return Cbc_getNumRows(model);
}

int MipsterModel::ncols() const
{
	return Cbc_getNumCols(model);
}

int MipsterModel::nnz() const
{
	return Cbc_getNumElements(model);
}

double MipsterModel::objOffset() const
{
	return offset;
}

ObjSense MipsterModel::objSense() const
{
	return (Cbc_getObjSense(model) > 0) ? ObjSense::MIN : ObjSense::MAX;
}

void MipsterModel::lbs(double *lb, int first, int last) const
{
	int count = checkRange(first, last, ncols());
	const double *src = Cbc_getColLower(model) + first;
	for (int i = 0; i < count; ++i)
		lb[i] = fromCbc(src[i]);
}

void MipsterModel::ubs(double *ub, int first, int last) const
{
	int count = checkRange(first, last, ncols());
	const double *src = Cbc_getColUpper(model) + first;
	for (int i = 0; i < count; ++i)
		ub[i] = fromCbc(src[i]);
}

void MipsterModel::objcoefs(double *obj, int first, int last) const
{
	int count = checkRange(first, last, ncols());
	const double *src = Cbc_getObjCoefficients(model) + first;
	std::copy(src, src + count, obj);
}

void MipsterModel::ctypes(char *ctype, int first, int last) const
{
	int count = checkRange(first, last, ncols());
	DOMINIQS_ASSERT(static_cast<int>(types.size()) == ncols());
	std::copy(types.begin() + first, types.begin() + first + count, ctype);
}

void MipsterModel::sense(char *sense, int first, int last) const
{
	int count = checkRange(first, last, nrows());
	const double *lo = Cbc_getRowLower(model) + first;
	const double *up = Cbc_getRowUpper(model) + first;
	double r = 0.0, rg = 0.0;
	for (int i = 0; i < count; ++i)
		rowFromBounds(fromCbc(lo[i]), fromCbc(up[i]), sense[i], r, rg);
}

void MipsterModel::rhs(double *rhs, int first, int last) const
{
	int count = checkRange(first, last, nrows());
	const double *lo = Cbc_getRowLower(model) + first;
	const double *up = Cbc_getRowUpper(model) + first;
	char s = 0;
	double rg = 0.0;
	for (int i = 0; i < count; ++i)
		rowFromBounds(fromCbc(lo[i]), fromCbc(up[i]), s, rhs[i], rg);
}

void MipsterModel::range(double *range, int first, int last) const
{
	int count = checkRange(first, last, nrows());
	const double *lo = Cbc_getRowLower(model) + first;
	const double *up = Cbc_getRowUpper(model) + first;
	char s = 0;
	double r = 0.0;
	for (int i = 0; i < count; ++i)
		rowFromBounds(fromCbc(lo[i]), fromCbc(up[i]), s, r, range[i]);
}

void MipsterModel::row(int ridx, dominiqs::SparseVector &row, char &sense, double &rhs, double &rngval) const
{
	DOMINIQS_ASSERT((ridx >= 0) && (ridx < nrows()));
	getVector(true, ridx, row);
	rowFromBounds(fromCbc(Cbc_getRowLower(model)[ridx]), fromCbc(Cbc_getRowUpper(model)[ridx]), sense, rhs, rngval);
	// Unlike rhs()/range() (CPLEX encoding, rhs = lower end), row() reports a ranged row as
	// [rhs-rngval, rhs], i.e. rhs = upper end, as CPXModel::row() does.
	if (sense == 'R')
		rhs += rngval;
}

void MipsterModel::rows(dominiqs::SparseMatrix &matrix) const
{
	getMatrix(true, matrix);
}

void MipsterModel::col(int cidx, dominiqs::SparseVector &col, char &type, double &lb, double &ub, double &obj) const
{
	DOMINIQS_ASSERT((cidx >= 0) && (cidx < ncols()));
	getVector(false, cidx, col);
	type = types[cidx];
	lb = fromCbc(Cbc_getColLower(model)[cidx]);
	ub = fromCbc(Cbc_getColUpper(model)[cidx]);
	obj = Cbc_getObjCoefficients(model)[cidx];
}

void MipsterModel::cols(dominiqs::SparseMatrix &matrix) const
{
	getMatrix(false, matrix);
}

void MipsterModel::colNames(std::vector<std::string> &names, int first, int last) const
{
	int count = checkRange(first, last, ncols());
	std::vector<char> buf(std::max<size_t>(Cbc_maxNameLength(model) + 1, 256));
	names.clear();
	names.reserve(count);
	for (int j = first; j <= last; ++j)
	{
		Cbc_getColName(model, j, buf.data(), buf.size());
		names.emplace_back(buf.data());
	}
}

void MipsterModel::rowNames(std::vector<std::string> &names, int first, int last) const
{
	int count = checkRange(first, last, nrows());
	std::vector<char> buf(std::max<size_t>(Cbc_maxNameLength(model) + 1, 256));
	names.clear();
	names.reserve(count);
	for (int i = first; i <= last; ++i)
	{
		Cbc_getRowName(model, i, buf.data(), buf.size());
		names.emplace_back(buf.data());
	}
}

/* Data modifications */
void MipsterModel::addEmptyCol(const std::string &name, char ctype, double lb, double ub, double obj)
{
	addCol(name, nullptr, nullptr, 0, ctype, lb, ub, obj);
}

void MipsterModel::addCol(const std::string &name, const int *idx, const double *val, int cnt, char ctype, double lb, double ub, double obj)
{
	DOMINIQS_ASSERT((ctype == 'B') || (ctype == 'I') || (ctype == 'C'));
	cnt = std::max(cnt, 0);
	std::vector<int> ind(idx, idx + cnt); // the C API takes non-const pointers
	std::vector<double> coef(val, val + cnt);
	std::string colName = name.empty() ? fmt::format("C{}", ncols()) : name;
	Cbc_addCol(model, colName.c_str(), toCbc(lb), toCbc(ub), obj, ctype == 'C' ? 0 : 1, cnt,
			   cnt ? ind.data() : nullptr, cnt ? coef.data() : nullptr);
	types.push_back(ctype);
	invalidateSolution();
}

void MipsterModel::addRow(const std::string &name, const int *idx, const double *val, int cnt, char sense, double rhs, double rngval)
{
	std::string rowName = name.empty() ? fmt::format("R{}", nrows()) : name;
	if (sense == 'L' || sense == 'G' || sense == 'E')
	{
		Cbc_addRow(model, rowName.c_str(), cnt, idx, val, sense, toCbc(rhs));
	}
	else if (sense == 'R')
	{
		// CPLEX semantics: [rhs, rhs + rngval] for rngval >= 0, [rhs + rngval, rhs] otherwise.
		double lo = (rngval >= 0.0) ? rhs : rhs + rngval;
		double up = (rngval >= 0.0) ? rhs + rngval : rhs;
		Cbc_addRow(model, rowName.c_str(), cnt, idx, val, 'L', toCbc(up));
		Cbc_setRowLower(model, nrows() - 1, toCbc(lo));
	}
	else
		throw std::runtime_error(fmt::format("MipsterModel::addRow: unsupported sense '{}'", sense));
	invalidateSolution();
}

void MipsterModel::delRow(int ridx)
{
	delRows(ridx, ridx);
}

void MipsterModel::delCol(int cidx)
{
	delCols(cidx, cidx);
}

void MipsterModel::delRows(int first, int last)
{
	int count = checkRange(first, last, nrows());
	std::vector<int> ind(count);
	for (int i = 0; i < count; ++i)
		ind[i] = first + i;
	Cbc_deleteRows(model, count, ind.data());
	invalidateSolution();
}

void MipsterModel::delCols(int first, int last)
{
	int count = checkRange(first, last, ncols());
	std::vector<int> ind(count);
	for (int i = 0; i < count; ++i)
		ind[i] = first + i;
	Cbc_deleteCols(model, count, ind.data());
	types.erase(types.begin() + first, types.begin() + last + 1);
	invalidateSolution();
}

void MipsterModel::objSense(ObjSense objsen)
{
	Cbc_setObjSense(model, objsen == ObjSense::MIN ? 1.0 : -1.0);
}

void MipsterModel::objOffset(double val)
{
	offset = val;
}

void MipsterModel::lb(int cidx, double val)
{
	Cbc_setColLower(model, cidx, toCbc(val));
}

void MipsterModel::lbs(int cnt, const int *cols, const double *values)
{
	for (int i = 0; i < cnt; ++i)
		Cbc_setColLower(model, cols[i], toCbc(values[i]));
}

void MipsterModel::ub(int cidx, double val)
{
	Cbc_setColUpper(model, cidx, toCbc(val));
}

void MipsterModel::ubs(int cnt, const int *cols, const double *values)
{
	for (int i = 0; i < cnt; ++i)
		Cbc_setColUpper(model, cols[i], toCbc(values[i]));
}

void MipsterModel::fixCol(int cidx, double val)
{
	lb(cidx, val);
	ub(cidx, val);
}

void MipsterModel::objcoef(int cidx, double val)
{
	Cbc_setObjCoeff(model, cidx, val);
}

void MipsterModel::objcoefs(int cnt, const int *cols, const double *values)
{
	for (int i = 0; i < cnt; ++i)
		Cbc_setObjCoeff(model, cols[i], values[i]);
}

void MipsterModel::ctype(int cidx, char val)
{
	setColType(cidx, val);
}

void MipsterModel::ctypes(int cnt, const int *cols, const char *values)
{
	for (int i = 0; i < cnt; ++i)
		setColType(cols[i], values[i]);
}

void MipsterModel::switchToLP()
{
	int n = ncols();
	for (int j = 0; j < n; ++j)
		if (types[j] != 'C')
			setColType(j, 'C');
}

void MipsterModel::switchToMIP()
{
	// no-op, exactly like CPXModel (feaspump.cpp relies on this behaviour)
}

/* Private interface */
MipsterModel *MipsterModel::clone_impl() const
{
	Cbc_Model *copy = Cbc_clone(model); // copies the LP basis too, so the clone warm starts
	if (!copy)
		throw std::runtime_error("MIPster: Cbc_clone failed");
	return new MipsterModel(copy, params, types, offset, solverOffset);
}

MipsterModel *MipsterModel::presolvedmodel_impl() const
{
	return nullptr; // no presolve, callers treat this as "no reductions"
}

void MipsterModel::updateModelVarBounds(std::optional<boost::dynamic_bitset<>> vars_entering_problem, std::optional<boost::dynamic_bitset<>> vars_leaving_problem)
{
	if (vars_entering_problem)
		for (auto i = vars_entering_problem->find_first(); i != boost::dynamic_bitset<>::npos; i = vars_entering_problem->find_next(i))
			Cbc_setColUpper(model, static_cast<int>(i), 1.0);
	if (vars_leaving_problem)
		for (auto i = vars_leaving_problem->find_first(); i != boost::dynamic_bitset<>::npos; i = vars_leaving_problem->find_next(i))
			Cbc_setColUpper(model, static_cast<int>(i), 0.0);
}

void MipsterModel::findSetOfConflictingVariables(boost::dynamic_bitset<> inactive_binary_vars, std::vector<int> &conflicting_constraints, std::vector<int> &conflicting_vars, bool optimize_set, double time_left)
{
	conflicting_vars.clear();
	conflicting_constraints.clear();
	dblParam(::DblParam::TimeLimit, time_left); // as CPXModel: the time limit stays set on this model

	if (!optimize_set)
		throw std::runtime_error("MIPster: conflict refinement (optimize_set=false) is not available in the C API");
	if (params.feasOptMode != 0)
	{
		static bool warned = false;
		if (!warned)
		{
			consoleWarn("MIPster: only FeasOpt mode MIN_SUM is implemented; using it instead of mode {}", params.feasOptMode);
			warned = true;
		}
	}

	consoleLog(" * Attempt to make kernel LP feasible");
	consoleLog(" * {} inactive binary vars considered for entering kernel (i.e., being activated: ub -> 1)", inactive_binary_vars.count());

	// CPXfeasopt in MIN_SUM mode with unit penalties on the upper bounds of the inactive binaries is
	// the LP: min sum_{j inactive} x_j with those upper bounds removed and all else unchanged.
	// The amount by which x_j exceeds its upper bound 0 is x_j itself.
	std::unique_ptr<MipsterModel> work(clone_impl());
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
