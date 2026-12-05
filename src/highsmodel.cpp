/**
 * @file highsmodel.cpp
 * @brief Implementation of MIPModelI for HiGHS (C++ API)
 *
 * See include/kernelpump/highsmodel.h for the design notes and docs/spec-highs-backend.md for the
 * method-by-method mapping.
 */

#include "kernelpump/highsmodel.h"
#include "kernelpump/feasopt_lp.h"
#include "kernelpump/rowbounds.h"

#include <signal.h>
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <fmt/format.h>
#include <utils/consolelog.h>
#include <utils/floats.h>

// Highs.h declares a global `enum class ObjSense`, and so does mipmodel.h. Rename HiGHS's enum in
// this translation unit only. The enum appears in the signature of two non-inline methods,
// Highs::changeObjectiveSense and Highs::getObjectiveSense, whose mangled names the rename would
// change: those two are reached through the C API (C linkage) instead. Every other use of the enum
// in Highs.h is inline or a data member, which the rename does not affect.
#define ObjSense HighsObjSense
#include <Highs.h>
#include <interfaces/highs_c_api.h>
#undef ObjSense

using kp::boundsFromRow;
using kp::rowFromBounds;

namespace
{
	volatile sig_atomic_t HiGHSModel_UserBreak = 0;

	void userSignalBreak(int)
	{
		HiGHSModel_UserBreak = 1;
	}

	/* Infinity translation: the code base uses INFBOUND (1e20), HiGHS kHighsInf (+inf). */
	inline double toHighs(double v)
	{
		if (v >= INFBOUND)
			return kHighsInf;
		if (v <= -INFBOUND)
			return -kHighsInf;
		return v;
	}

	inline double fromHighs(double v)
	{
		if (v >= INFBOUND)
			return INFBOUND;
		if (v <= -INFBOUND)
			return -INFBOUND;
		return v;
	}

	inline void check(HighsStatus status, const char *what)
	{
		if (status == HighsStatus::kError)
			throw std::runtime_error(fmt::format("HiGHS: {} failed", what));
	}

	std::unique_ptr<Highs> newQuietHighs()
	{
		auto h = std::make_unique<Highs>();
		h->setOptionValue("output_flag", false);
		return h;
	}

	inline bool isFeasibleStatus(HighsInt solutionStatus)
	{
		return solutionStatus == kSolutionStatusFeasible;
	}
} // namespace

std::string HiGHSModel::version()
{
	return highsVersion();
}

HiGHSModel::HiGHSModel() : highs(newQuietHighs())
{
	installCallback();
}

HiGHSModel::HiGHSModel(std::unique_ptr<Highs> _highs, const HiGHSParams &_params, const std::vector<char> &_types)
	: highs(std::move(_highs)), params(_params), types(_types)
{
	DOMINIQS_ASSERT(highs);
	installCallback();
}

HiGHSModel::~HiGHSModel()
{
	if (restoreSignalHandler)
		handleCtrlC(false);
}

/* Helpers */
int HiGHSModel::checkRange(int &first, int &last, int size) const
{
	DOMINIQS_ASSERT((first >= 0) && (first < size));
	if (last == -1)
		last = size - 1;
	DOMINIQS_ASSERT((last >= 0) && (last < size));
	DOMINIQS_ASSERT(first <= last);
	return last - first + 1;
}

void HiGHSModel::invalidateSolution()
{
	// Only structural changes (rows/columns added or removed, a new model read) come here. Bound and
	// objective changes keep the last solution queryable, as with the other backends.
	lastSolve = LastSolve::None;
	result = SolveResult();
}

void HiGHSModel::recordResult(LastSolve kind)
{
	lastSolve = kind;
	const HighsInfo &info = highs->getInfo();
	const HighsSolution &solution = highs->getSolution();
	result = SolveResult();
	result.modelStatus = static_cast<int>(highs->getModelStatus());
	result.primalStatus = static_cast<int>(info.primal_solution_status);
	result.hasPoint = solution.value_valid && static_cast<int>(solution.col_value.size()) == ncols();
	if (result.hasPoint)
		result.x = solution.col_value;
	result.hasDuals = (kind == LastSolve::LP) && solution.dual_valid && static_cast<int>(solution.col_dual.size()) == ncols();
	if (result.hasDuals)
		result.dj = solution.col_dual;
	result.simplexIterations = std::max<int>(static_cast<int>(info.simplex_iteration_count), 0);
	result.ipmIterations = std::max<int>(static_cast<int>(info.ipm_iteration_count), 0);
	result.pdlpIterations = std::max<int>(static_cast<int>(info.pdlp_iteration_count), 0);
	result.nodes = (kind == LastSolve::MIP) ? std::max<long long>(info.mip_node_count, 0) : 0;
	result.mipDualBound = info.mip_dual_bound;
}

void HiGHSModel::installCallback()
{
	// Ctrl-C: the signal handler only sets a flag; the interrupt callbacks hand it to the solver.
	auto callback = [](int, const std::string &, const HighsCallbackOutput *, HighsCallbackInput *dataIn, void *)
	{
		if (HiGHSModel_UserBreak && dataIn)
			dataIn->user_interrupt = true;
	};
	check(highs->setCallback(callback, nullptr), "setCallback");
	check(highs->startCallback(kCallbackSimplexInterrupt), "startCallback");
	check(highs->startCallback(kCallbackIpmInterrupt), "startCallback");
	check(highs->startCallback(kCallbackMipInterrupt), "startCallback");
}

void HiGHSModel::applyParams()
{
	Highs &h = *highs;
	h.setOptionValue("output_flag", params.logging);
	h.setOptionValue("log_to_console", params.logging);
	h.setOptionValue("threads", static_cast<HighsInt>(std::max(params.threads, 0)));
	h.setOptionValue("random_seed", static_cast<HighsInt>(std::max(params.seed, 0)));
	h.setOptionValue("mip_max_improving_sols", static_cast<HighsInt>(std::max(params.solutionLimit, 1)));
	h.setOptionValue("mip_max_nodes", static_cast<HighsInt>(std::max(params.nodeLimit, 0)));
	h.setOptionValue("simplex_iteration_limit", static_cast<HighsInt>(std::max(params.iterLimit, 0)));
	h.setOptionValue("ipm_iteration_limit", static_cast<HighsInt>(std::max(params.iterLimit, 0)));
	h.setOptionValue("presolve", params.presolve ? "choose" : "off");
	h.setOptionValue("primal_feasibility_tolerance", params.feasibilityTolerance);
	h.setOptionValue("mip_feasibility_tolerance", params.integralityTolerance);
	h.setOptionValue("mip_heuristic_effort", params.emphasis == 1 ? 0.3 : 0.05);
	// HiGHS compares time_limit with a run clock that accumulates over the lifetime of the Highs
	// object (HighsTimer::start() does not reset it), so the limit of this solve starts from there.
	double limit = (params.timeLimit >= INFBOUND) ? kHighsInf : h.getRunTime() + std::max(params.timeLimit, 0.0);
	h.setOptionValue("time_limit", limit);
}

void HiGHSModel::setColType(int cidx, char type)
{
	DOMINIQS_ASSERT((type == 'B') || (type == 'I') || (type == 'C'));
	check(highs->changeColIntegrality(cidx, type == 'C' ? HighsVarType::kContinuous : HighsVarType::kInteger), "changeColIntegrality");
	if (type == 'B')
	{
		const HighsLp &lp = highs->getLp();
		check(highs->changeColBounds(cidx, std::max(lp.col_lower_[cidx], 0.0), std::min(lp.col_upper_[cidx], 1.0)), "changeColBounds");
	}
	types[cidx] = type;
}

void HiGHSModel::getVector(bool byRow, int index, dominiqs::SparseVector &vec) const
{
	HighsInt num = 0, nz = 0, start = 0;
	int len = byRow ? ncols() : nrows();
	std::vector<HighsInt> ind(std::max(len, 1));
	std::vector<double> val(std::max(len, 1));
	if (byRow)
		check(highs->getRows(index, index, num, nullptr, nullptr, nz, &start, ind.data(), val.data()), "getRows");
	else
		check(highs->getCols(index, index, num, nullptr, nullptr, nullptr, nz, &start, ind.data(), val.data()), "getCols");
	if (nz <= 0)
	{
		vec.clear();
		return;
	}
	vec.resize(nz);
	for (HighsInt k = 0; k < nz; ++k)
	{
		vec.idx()[k] = static_cast<int>(ind[k]);
		vec.coef()[k] = val[k];
	}
}

void HiGHSModel::getMatrix(bool byRow, dominiqs::SparseMatrix &matrix) const
{
	int len = byRow ? nrows() : ncols();
	int total = nnz();
	matrix.k = len;
	matrix.matbeg.assign(len, 0);
	matrix.matind.assign(total, 0);
	matrix.matval.assign(total, 0.0);
	matrix.nnz = 0;
	if (len == 0)
		return;
	HighsInt num = 0, nz = 0;
	std::vector<HighsInt> start(len), ind(std::max(total, 1));
	std::vector<double> val(std::max(total, 1));
	if (byRow)
		check(highs->getRows(0, len - 1, num, nullptr, nullptr, nz, start.data(), ind.data(), val.data()), "getRows");
	else
		check(highs->getCols(0, len - 1, num, nullptr, nullptr, nullptr, nz, start.data(), ind.data(), val.data()), "getCols");
	for (int i = 0; i < len; ++i)
		matrix.matbeg[i] = static_cast<int>(start[i]);
	for (HighsInt k = 0; k < nz; ++k)
	{
		matrix.matind[k] = static_cast<int>(ind[k]);
		matrix.matval[k] = val[k];
	}
	matrix.matind.resize(nz);
	matrix.matval.resize(nz);
	matrix.nnz = static_cast<int>(nz);
}

/* Read/Write */
void HiGHSModel::readModel(const std::string &filename)
{
	auto loaded = newQuietHighs();
	HighsStatus status = loaded->readModel(filename);
	if (status == HighsStatus::kError)
		throw std::runtime_error(fmt::format("HiGHS: error reading {}", filename));
	highs = std::move(loaded);
	installCallback();
	invalidateSolution();
	constraints = nullptr; // cached data of the previous model, if any
	dependency = nullptr;

	const HighsLp &lp = highs->getLp();
	int n = ncols();
	types.assign(n, 'C');
	if (!lp.integrality_.empty())
		for (int j = 0; j < n; ++j)
		{
			if (lp.integrality_[j] == HighsVarType::kInteger)
				types[j] = (lp.col_lower_[j] == 0.0 && lp.col_upper_[j] == 1.0) ? 'B' : 'I';
			else if (lp.integrality_[j] != HighsVarType::kContinuous)
				throw std::runtime_error(fmt::format("HiGHS: column {} of {} is semi-continuous or semi-integer, which is not supported", j, filename));
		}
}

void HiGHSModel::writeModel(const std::string &filename, const std::string &format) const
{
	std::string target = filename;
	if (!format.empty())
	{
		std::string ext = format;
		std::transform(ext.begin(), ext.end(), ext.begin(), [](unsigned char c)
					   { return static_cast<char>(std::tolower(c)); });
		if (ext != "lp" && ext != "mps")
			throw std::runtime_error(fmt::format("HiGHS: cannot write format {}", format));
		target = filename + "." + ext;
	}
	check(highs->writeModel(target), "writeModel");
}

void HiGHSModel::writeSol(const std::string &filename) const
{
	check(highs->writeSolution(filename, kSolutionStyleRaw), "writeSolution");
}

/* Solve */
int HiGHSModel::status() const
{
	return result.modelStatus;
}

bool HiGHSModel::lpopt(char method, bool decrease_tol, bool initial)
{
	// Like CPXModel: never throw on solve failures, subproblems may well be infeasible.
	// decrease_tol and initial are ignored, as in CPXModel.
	(void)decrease_tol;
	(void)initial;
	applyParams();
	Highs &h = *highs;
	switch (method)
	{
	case 'S': // automatic
		h.setOptionValue("solver", "choose");
		h.setOptionValue("run_crossover", "on");
		break;
	case 'P':
		h.setOptionValue("solver", "simplex");
		h.setOptionValue("simplex_strategy", static_cast<HighsInt>(4)); // 4 = primal
		break;
	case 'D':
		h.setOptionValue("solver", "simplex");
		h.setOptionValue("simplex_strategy", static_cast<HighsInt>(1)); // 1 = dual (serial)
		break;
	case 'B':
		h.setOptionValue("solver", "ipm");
		h.setOptionValue("run_crossover", "on");
		break;
	case 'A': // barrier without crossover (counterpart of CPX_NONBASIC_SOLN)
		h.setOptionValue("solver", "ipm");
		h.setOptionValue("run_crossover", "off");
		break;
	default:
		throw std::runtime_error("Unexpected method for lpopt");
	}
	// The LP relaxation even if integrality is still present (switchToLP() not called).
	h.setOptionValue("solve_relaxation", true);
	HighsStatus status = h.run();
	recordResult(LastSolve::LP);
	return status != HighsStatus::kError;
}

bool HiGHSModel::mipopt()
{
	applyParams();
	Highs &h = *highs;
	h.setOptionValue("solver", "choose");
	h.setOptionValue("run_crossover", "on");
	h.setOptionValue("solve_relaxation", false);
	if (params.timeLimit <= 0.0)
	{
		// no time left: report "limit reached, nothing found" without solving
		invalidateSolution();
		lastSolve = LastSolve::MIP;
		result.modelStatus = static_cast<int>(HighsModelStatus::kTimeLimit);
		return true;
	}
	h.run();
	recordResult(LastSolve::MIP);
	return true;
}

bool HiGHSModel::isInfeasibleOrTimeReached()
{
	// Same cases as CPXModel: proven infeasible or time limit; for a MIP solve also "no incumbent".
	if (lastSolve == LastSolve::None)
		return false;
	auto st = static_cast<HighsModelStatus>(result.modelStatus);
	if (st == HighsModelStatus::kInfeasible || st == HighsModelStatus::kUnboundedOrInfeasible || st == HighsModelStatus::kTimeLimit)
		return true;
	if (lastSolve == LastSolve::MIP)
		return !isFeasibleStatus(result.primalStatus);
	return false;
}

/* Proven infeasible, as opposed to stopped by a limit; see MIPModelI::isProvenInfeasible. As in
 * CPXModel, "infeasible or unbounded" counts (CPX_STAT_INForUNBD). */
bool HiGHSModel::isProvenInfeasible() const
{
	if (lastSolve == LastSolve::None)
		return false;
	auto st = static_cast<HighsModelStatus>(result.modelStatus);
	if (st != HighsModelStatus::kInfeasible && st != HighsModelStatus::kUnboundedOrInfeasible)
		return false;
	return lastSolve == LastSolve::LP || !isFeasibleStatus(result.primalStatus);
}

/* Presolve/postsolve: not supported in v1, see the header. */
bool HiGHSModel::presolve()
{
	static bool warned = false;
	if (!warned)
	{
		consoleWarn("HiGHS: MIP presolve is not supported yet; running on the original model");
		warned = true;
	}
	return true;
}

void HiGHSModel::postsolve()
{
	// no-op
}

std::vector<double> HiGHSModel::postsolveSolution(const std::vector<double> &preX) const
{
	return preX; // no presolve, solution spaces coincide
}

std::vector<double> HiGHSModel::presolveSolution(const std::vector<double> &origX) const
{
	return origX;
}

/* Get solution */
double HiGHSModel::objval() const
{
	if (lastSolve == LastSolve::None || !result.hasPoint)
		throw std::runtime_error("HiGHS: no solution available");
	// c'x plus the current offset, so that objOffset()/objective changes after the solve show up,
	// as with MipsterModel.
	const HighsLp &lp = highs->getLp();
	double value = lp.offset_;
	for (size_t j = 0; j < result.x.size(); ++j)
		value += lp.col_cost_[j] * result.x[j];
	return value;
}

void HiGHSModel::sol(double *x, int first, int last) const
{
	int count = checkRange(first, last, ncols());
	if (lastSolve == LastSolve::None || !result.hasPoint)
		throw std::runtime_error("HiGHS: no solution available");
	std::copy(result.x.begin() + first, result.x.begin() + first + count, x);
}

void HiGHSModel::reduced_costs(double *x, int first, int last) const
{
	int count = checkRange(first, last, ncols());
	if (lastSolve != LastSolve::LP || !result.hasDuals)
		throw std::runtime_error("HiGHS: reduced costs are only available after an LP solve");
	std::copy(result.dj.begin() + first, result.dj.begin() + first + count, x);
}

bool HiGHSModel::isPrimalFeas() const
{
	if (lastSolve == LastSolve::None)
		return false;
	return isFeasibleStatus(result.primalStatus) && result.hasPoint;
}

/* Parameters */
void HiGHSModel::handleCtrlC(bool flag)
{
	if (flag)
	{
		HiGHSModel_UserBreak = 0;
		previousHandler = ::signal(SIGINT, userSignalBreak);
		restoreSignalHandler = true;
	}
	else if (restoreSignalHandler)
	{
		::signal(SIGINT, previousHandler);
		restoreSignalHandler = false;
	}
}

bool HiGHSModel::aborted() const
{
	return HiGHSModel_UserBreak;
}

void HiGHSModel::seed(int seed)
{
	params.seed = seed;
}

void HiGHSModel::logging(bool log)
{
	params.logging = log;
}

int HiGHSModel::intParam(IntParam which) const
{
	switch (which)
	{
	case IntParam::Threads:
		return params.threads;
	case IntParam::SolutionLimit:
		return params.solutionLimit;
	case IntParam::NodeLimit:
		return params.nodeLimit;
	case IntParam::IterLimit:
		return params.iterLimit;
	case IntParam::PdlpWarmStart:
		return params.pdlpWarmStart;
	case IntParam::Presolve:
		return params.presolve;
	case IntParam::FeasOptMode:
		return params.feasOptMode;
	case IntParam::Emphasis:
		return params.emphasis;
	default:
		throw std::runtime_error("Unknown integer parameter");
	}
}

void HiGHSModel::intParam(IntParam which, int value)
{
	switch (which)
	{
	case IntParam::Threads:
		params.threads = value;
		break;
	case IntParam::SolutionLimit:
		params.solutionLimit = value;
		break;
	case IntParam::NodeLimit:
		params.nodeLimit = value;
		break;
	case IntParam::IterLimit:
		params.iterLimit = value;
		break;
	case IntParam::PdlpWarmStart:
		params.pdlpWarmStart = value;
		break;
	case IntParam::Presolve:
		params.presolve = value ? 1 : 0;
		break;
	case IntParam::FeasOptMode:
		params.feasOptMode = value;
		break;
	case IntParam::Emphasis:
		params.emphasis = value;
		break;
	default:
		throw std::runtime_error("Unknown integer parameter");
	}
}

double HiGHSModel::dblParam(DblParam which) const
{
	switch (which)
	{
	case DblParam::TimeLimit:
		return params.timeLimit;
	case DblParam::FeasibilityTolerance:
		return params.feasibilityTolerance;
	case DblParam::IntegralityTolerance:
		return params.integralityTolerance;
	case DblParam::WorkMem:
		return params.workMem;
	case DblParam::PdlpTolerance:
	case DblParam::PdlpToleranceDecreaseFactor:
		return 0.0; // no PDLP in this backend
	default:
		throw std::runtime_error("Unknown double parameter");
	}
}

void HiGHSModel::dblParam(DblParam which, double value)
{
	switch (which)
	{
	case DblParam::TimeLimit:
		params.timeLimit = fromHighs(value);
		break;
	case DblParam::FeasibilityTolerance:
		params.feasibilityTolerance = value;
		break;
	case DblParam::IntegralityTolerance:
		params.integralityTolerance = value;
		break;
	case DblParam::WorkMem:
		params.workMem = value;
		break;
	case DblParam::PdlpTolerance:
	case DblParam::PdlpToleranceDecreaseFactor:
		break; // no PDLP in this backend
	default:
		throw std::runtime_error("Unknown double parameter");
	}
}

int HiGHSModel::intAttr(IntAttr which) const
{
	switch (which)
	{
	case IntAttr::Nodes:
		return static_cast<int>(std::min<long long>(result.nodes, std::numeric_limits<int>::max()));
	case IntAttr::NodesLeft: // not reported by HiGHS
		return 0;
	case IntAttr::SimplexIterations:
		return result.simplexIterations;
	case IntAttr::BarrierIterations:
		return result.ipmIterations;
	case IntAttr::PDLPIterations:
		return result.pdlpIterations;
	default:
		throw std::runtime_error("Unknown integer attribute");
	}
}

double HiGHSModel::dblAttr(DblAttr which) const
{
	switch (which)
	{
	case DblAttr::MIPDualBound:
		if (lastSolve != LastSolve::MIP)
			throw std::runtime_error("HiGHS: no MIP solve to take a dual bound from");
		return fromHighs(result.mipDualBound);
	default:
		throw std::runtime_error("Unknown double attribute");
	}
}

void HiGHSModel::terminationReason(std::string &reason)
{
	if (lastSolve == LastSolve::None)
		reason = "-";
	else
		reason = highs->modelStatusToString(static_cast<HighsModelStatus>(result.modelStatus));
}

/* Access model data */
int HiGHSModel::nrows() const
{
	return static_cast<int>(highs->getNumRow());
}

int HiGHSModel::ncols() const
{
	return static_cast<int>(highs->getNumCol());
}

int HiGHSModel::nnz() const
{
	return static_cast<int>(highs->getNumNz());
}

double HiGHSModel::objOffset() const
{
	return highs->getLp().offset_;
}

ObjSense HiGHSModel::objSense() const
{
	HighsInt sense = 1;
	Highs_getObjectiveSense(highs.get(), &sense);
	return (sense == kHighsObjSenseMaximize) ? ObjSense::MAX : ObjSense::MIN;
}

void HiGHSModel::lbs(double *lb, int first, int last) const
{
	int count = checkRange(first, last, ncols());
	const std::vector<double> &src = highs->getLp().col_lower_;
	for (int j = 0; j < count; ++j)
		lb[j] = fromHighs(src[first + j]);
}

void HiGHSModel::ubs(double *ub, int first, int last) const
{
	int count = checkRange(first, last, ncols());
	const std::vector<double> &src = highs->getLp().col_upper_;
	for (int j = 0; j < count; ++j)
		ub[j] = fromHighs(src[first + j]);
}

void HiGHSModel::objcoefs(double *obj, int first, int last) const
{
	int count = checkRange(first, last, ncols());
	const std::vector<double> &src = highs->getLp().col_cost_;
	std::copy(src.begin() + first, src.begin() + first + count, obj);
}

void HiGHSModel::ctypes(char *ctype, int first, int last) const
{
	int count = checkRange(first, last, ncols());
	std::copy(types.begin() + first, types.begin() + first + count, ctype);
}

void HiGHSModel::sense(char *sense, int first, int last) const
{
	int count = checkRange(first, last, nrows());
	const HighsLp &lp = highs->getLp();
	double r = 0.0, rg = 0.0;
	for (int i = 0; i < count; ++i)
		rowFromBounds(fromHighs(lp.row_lower_[first + i]), fromHighs(lp.row_upper_[first + i]), sense[i], r, rg);
}

void HiGHSModel::rhs(double *rhs, int first, int last) const
{
	int count = checkRange(first, last, nrows());
	const HighsLp &lp = highs->getLp();
	char s = 0;
	double rg = 0.0;
	for (int i = 0; i < count; ++i)
		rowFromBounds(fromHighs(lp.row_lower_[first + i]), fromHighs(lp.row_upper_[first + i]), s, rhs[i], rg);
}

void HiGHSModel::range(double *range, int first, int last) const
{
	int count = checkRange(first, last, nrows());
	const HighsLp &lp = highs->getLp();
	char s = 0;
	double r = 0.0;
	for (int i = 0; i < count; ++i)
		rowFromBounds(fromHighs(lp.row_lower_[first + i]), fromHighs(lp.row_upper_[first + i]), s, r, range[i]);
}

void HiGHSModel::row(int ridx, dominiqs::SparseVector &row, char &sense, double &rhs, double &rngval) const
{
	DOMINIQS_ASSERT((ridx >= 0) && (ridx < nrows()));
	getVector(true, ridx, row);
	const HighsLp &lp = highs->getLp();
	rowFromBounds(fromHighs(lp.row_lower_[ridx]), fromHighs(lp.row_upper_[ridx]), sense, rhs, rngval);
	// Unlike rhs()/range() (CPLEX encoding, rhs = lower end), row() reports a ranged row as
	// [rhs-rngval, rhs], i.e. rhs = upper end, as CPXModel::row() does.
	if (sense == 'R')
		rhs += rngval;
}

void HiGHSModel::rows(dominiqs::SparseMatrix &matrix) const
{
	getMatrix(true, matrix);
}

void HiGHSModel::col(int cidx, dominiqs::SparseVector &col, char &type, double &lb, double &ub, double &obj) const
{
	DOMINIQS_ASSERT((cidx >= 0) && (cidx < ncols()));
	getVector(false, cidx, col);
	const HighsLp &lp = highs->getLp();
	type = types[cidx];
	lb = fromHighs(lp.col_lower_[cidx]);
	ub = fromHighs(lp.col_upper_[cidx]);
	obj = lp.col_cost_[cidx];
}

void HiGHSModel::cols(dominiqs::SparseMatrix &matrix) const
{
	getMatrix(false, matrix);
}

void HiGHSModel::colNames(std::vector<std::string> &names, int first, int last) const
{
	int count = checkRange(first, last, ncols());
	const std::vector<std::string> &src = highs->getLp().col_names_;
	names.resize(count);
	for (int j = 0; j < count; ++j)
		names[j] = (first + j < static_cast<int>(src.size()) && !src[first + j].empty()) ? src[first + j] : fmt::format("C{}", first + j);
}

void HiGHSModel::rowNames(std::vector<std::string> &names, int first, int last) const
{
	int count = checkRange(first, last, nrows());
	const std::vector<std::string> &src = highs->getLp().row_names_;
	names.resize(count);
	for (int i = 0; i < count; ++i)
		names[i] = (first + i < static_cast<int>(src.size()) && !src[first + i].empty()) ? src[first + i] : fmt::format("R{}", first + i);
}

/* Data modifications */
void HiGHSModel::addEmptyCol(const std::string &name, char ctype, double lb, double ub, double obj)
{
	addCol(name, nullptr, nullptr, 0, ctype, lb, ub, obj);
}

void HiGHSModel::addCol(const std::string &name, const int *idx, const double *val, int cnt, char ctype, double lb, double ub, double obj)
{
	DOMINIQS_ASSERT((ctype == 'B') || (ctype == 'I') || (ctype == 'C'));
	cnt = std::max(cnt, 0);
	std::vector<HighsInt> ind(idx, idx + cnt);
	check(highs->addCol(obj, toHighs(lb), toHighs(ub), cnt, cnt ? ind.data() : nullptr, cnt ? val : nullptr), "addCol");
	int j = ncols() - 1;
	types.push_back('C');
	if (ctype != 'C')
		setColType(j, ctype);
	check(highs->passColName(j, name.empty() ? fmt::format("C{}", j) : name), "passColName");
	invalidateSolution();
}

void HiGHSModel::addRow(const std::string &name, const int *idx, const double *val, int cnt, char sense, double rhs, double rngval)
{
	double lo = 0.0, up = 0.0;
	if (sense == 'N' || !boundsFromRow(sense, rhs, rngval, lo, up))
		throw std::runtime_error(fmt::format("HiGHSModel::addRow: unsupported sense '{}'", sense));
	cnt = std::max(cnt, 0);
	std::vector<HighsInt> ind(idx, idx + cnt);
	check(highs->addRow(toHighs(lo), toHighs(up), cnt, cnt ? ind.data() : nullptr, cnt ? val : nullptr), "addRow");
	int i = nrows() - 1;
	check(highs->passRowName(i, name.empty() ? fmt::format("R{}", i) : name), "passRowName");
	invalidateSolution();
}

void HiGHSModel::delRow(int ridx)
{
	delRows(ridx, ridx);
}

void HiGHSModel::delCol(int cidx)
{
	delCols(cidx, cidx);
}

void HiGHSModel::delRows(int first, int last)
{
	checkRange(first, last, nrows());
	check(highs->deleteRows(first, last), "deleteRows");
	invalidateSolution();
}

void HiGHSModel::delCols(int first, int last)
{
	checkRange(first, last, ncols());
	check(highs->deleteCols(first, last), "deleteCols");
	types.erase(types.begin() + first, types.begin() + last + 1);
	invalidateSolution();
}

void HiGHSModel::objSense(ObjSense objsen)
{
	HighsInt sense = (objsen == ObjSense::MAX) ? kHighsObjSenseMaximize : kHighsObjSenseMinimize;
	if (Highs_changeObjectiveSense(highs.get(), sense) == kHighsStatusError)
		throw std::runtime_error("HiGHS: changeObjectiveSense failed");
}

void HiGHSModel::objOffset(double val)
{
	check(highs->changeObjectiveOffset(val), "changeObjectiveOffset");
}

void HiGHSModel::lb(int cidx, double val)
{
	check(highs->changeColBounds(cidx, toHighs(val), highs->getLp().col_upper_[cidx]), "changeColBounds");
}

void HiGHSModel::lbs(int cnt, const int *cols, const double *values)
{
	if (cnt <= 0)
		return;
	const HighsLp &lp = highs->getLp();
	std::vector<HighsInt> set(cols, cols + cnt);
	std::vector<double> lower(cnt), upper(cnt);
	for (int k = 0; k < cnt; ++k)
	{
		lower[k] = toHighs(values[k]);
		upper[k] = lp.col_upper_[cols[k]];
	}
	check(highs->changeColsBounds(cnt, set.data(), lower.data(), upper.data()), "changeColsBounds");
}

void HiGHSModel::ub(int cidx, double val)
{
	check(highs->changeColBounds(cidx, highs->getLp().col_lower_[cidx], toHighs(val)), "changeColBounds");
}

void HiGHSModel::ubs(int cnt, const int *cols, const double *values)
{
	if (cnt <= 0)
		return;
	const HighsLp &lp = highs->getLp();
	std::vector<HighsInt> set(cols, cols + cnt);
	std::vector<double> lower(cnt), upper(cnt);
	for (int k = 0; k < cnt; ++k)
	{
		lower[k] = lp.col_lower_[cols[k]];
		upper[k] = toHighs(values[k]);
	}
	check(highs->changeColsBounds(cnt, set.data(), lower.data(), upper.data()), "changeColsBounds");
}

void HiGHSModel::fixCol(int cidx, double val)
{
	check(highs->changeColBounds(cidx, toHighs(val), toHighs(val)), "changeColBounds");
}

void HiGHSModel::objcoef(int cidx, double val)
{
	check(highs->changeColCost(cidx, val), "changeColCost");
}

void HiGHSModel::objcoefs(int cnt, const int *cols, const double *values)
{
	if (cnt <= 0)
		return;
	std::vector<HighsInt> set(cols, cols + cnt);
	check(highs->changeColsCost(cnt, set.data(), values), "changeColsCost");
}

void HiGHSModel::ctype(int cidx, char val)
{
	setColType(cidx, val);
}

void HiGHSModel::ctypes(int cnt, const int *cols, const char *values)
{
	for (int k = 0; k < cnt; ++k)
		setColType(cols[k], values[k]);
}

void HiGHSModel::switchToLP()
{
	// Every column continuous, in HiGHS and in the mirror (CPXchgprobtype to LP does the same).
	int n = ncols();
	types.assign(n, 'C');
	if (n == 0 || highs->getLp().integrality_.empty())
		return;
	std::vector<HighsVarType> continuous(n, HighsVarType::kContinuous);
	check(highs->changeColsIntegrality(0, n - 1, continuous.data()), "changeColsIntegrality");
}

void HiGHSModel::switchToMIP()
{
	// no-op, exactly like CPXModel (feaspump.cpp relies on this behaviour)
}

/* Private interface */
HiGHSModel *HiGHSModel::clone_impl() const
{
	auto copy = newQuietHighs();
	check(copy->passOptions(highs->getOptions()), "passOptions");
	check(copy->passModel(highs->getLp()), "passModel");
	// Copy the basis so that the clone warm starts, as Cbc_clone and CPXcloneprob do.
	if (highs->getBasis().valid)
		copy->setBasis(highs->getBasis());
	return new HiGHSModel(std::move(copy), params, types);
}

HiGHSModel *HiGHSModel::presolvedmodel_impl() const
{
	return nullptr; // no presolve, callers treat this as "no reductions"
}

void HiGHSModel::updateModelVarBounds(std::optional<boost::dynamic_bitset<>> vars_entering_problem, std::optional<boost::dynamic_bitset<>> vars_leaving_problem)
{
	// One HiGHS call per direction instead of one per variable.
	auto apply = [this](const boost::dynamic_bitset<> &vars, double upper)
	{
		std::vector<int> set;
		set.reserve(vars.count());
		for (auto i = vars.find_first(); i != boost::dynamic_bitset<>::npos; i = vars.find_next(i))
			set.push_back(static_cast<int>(i));
		std::vector<double> values(set.size(), upper);
		ubs(static_cast<int>(set.size()), set.data(), values.data());
	};
	if (vars_entering_problem)
		apply(*vars_entering_problem, 1.0);
	if (vars_leaving_problem)
		apply(*vars_leaving_problem, 0.0);
}

void HiGHSModel::findSetOfConflictingVariables(boost::dynamic_bitset<> inactive_binary_vars, std::vector<int> &conflicting_constraints, std::vector<int> &conflicting_vars, bool optimize_set, double time_left)
{
	conflicting_vars.clear();
	conflicting_constraints.clear();
	dblParam(DblParam::TimeLimit, time_left); // as CPXModel: the time limit stays set on this model

	if (!optimize_set)
		throw std::runtime_error("HiGHS: conflict refinement (optimize_set=false) is not implemented");
	if (params.feasOptMode != 0)
	{
		static bool warned = false;
		if (!warned)
		{
			consoleWarn("HiGHS: only FeasOpt mode MIN_SUM is implemented; using it instead of mode {}", params.feasOptMode);
			warned = true;
		}
	}

	consoleLog(" * Attempt to make kernel LP feasible");
	consoleLog(" * {} inactive binary vars considered for entering kernel (i.e., being activated: ub -> 1)", inactive_binary_vars.count());

	// CPXfeasopt in MIN_SUM mode with unit penalties on the upper bounds of the inactive binaries,
	// solved as an LP on a clone (see feasopt_lp.h).
	feasOptMinSumByLP(*this, inactive_binary_vars, conflicting_constraints, conflicting_vars);
}
