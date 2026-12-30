/**
 * @file mosekmodel.cpp
 * @brief Implementation of MIPModelI for MOSEK through the C API.
 */

#include "kernelpump/mosekmodel.h"
#include "kernelpump/feasopt_lp.h"
#include "kernelpump/rowbounds.h"

#include <csignal>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <limits>
#include <stdexcept>
#include <fmt/format.h>
#include <utils/consolelog.h>

using kp::boundsFromRow;
using kp::rowFromBounds;

namespace
{
	volatile std::sig_atomic_t MosekModel_UserBreak = 0;

	void userSignalBreak(int)
	{
		MosekModel_UserBreak = 1;
	}

	void checkMosek(MSKrescodee code, const char *operation)
	{
		if (code == MSK_RES_OK)
			return;
		char message[1024] = {};
		if (MSK_rescodetostr(code, message) != MSK_RES_OK || message[0] == '\0')
			std::snprintf(message, sizeof(message), "MOSEK response code %d", static_cast<int>(code));
		throw std::runtime_error(fmt::format("MOSEK: {} failed: {}", operation, message));
	}

	inline double toMosek(double value)
	{
		if (value >= INFBOUND)
			return MSK_INFINITY;
		if (value <= -INFBOUND)
			return -MSK_INFINITY;
		return value;
	}

	inline double fromMosek(double value)
	{
		if (value >= INFBOUND)
			return INFBOUND;
		if (value <= -INFBOUND)
			return -INFBOUND;
		return value;
	}

	void boundsToMosek(double lower, double upper, MSKboundkeye &key, double &mosekLower, double &mosekUpper)
	{
		mosekLower = toMosek(lower);
		mosekUpper = toMosek(upper);
		const bool noLower = lower <= -INFBOUND;
		const bool noUpper = upper >= INFBOUND;
		if (noLower && noUpper)
			key = MSK_BK_FR;
		else if (noLower)
			key = MSK_BK_UP;
		else if (noUpper)
			key = MSK_BK_LO;
		else if (lower == upper)
			key = MSK_BK_FX;
		else
			key = MSK_BK_RA;
	}

	void boundsFromMosek(MSKboundkeye key, double lower, double upper, double &mosekLower, double &mosekUpper)
	{
		switch (key)
		{
		case MSK_BK_LO:
			mosekLower = fromMosek(lower);
			mosekUpper = INFBOUND;
			break;
		case MSK_BK_UP:
			mosekLower = -INFBOUND;
			mosekUpper = fromMosek(upper);
			break;
		case MSK_BK_FX:
			mosekLower = mosekUpper = fromMosek(lower);
			break;
		case MSK_BK_FR:
			mosekLower = -INFBOUND;
			mosekUpper = INFBOUND;
			break;
		case MSK_BK_RA:
			mosekLower = fromMosek(lower);
			mosekUpper = fromMosek(upper);
			break;
		default:
			throw std::runtime_error("MOSEK: unexpected bound key");
		}
	}

	bool primalFeasibleStatus(int status)
	{
		return status == MSK_SOL_STA_OPTIMAL || status == MSK_SOL_STA_PRIM_FEAS ||
			   status == MSK_SOL_STA_PRIM_AND_DUAL_FEAS || status == MSK_SOL_STA_INTEGER_OPTIMAL;
	}

	bool isMosekTermination(MSKrescodee code)
	{
		switch (code)
		{
		case MSK_RES_TRM_MAX_ITERATIONS:
		case MSK_RES_TRM_MAX_TIME:
		case MSK_RES_TRM_OBJECTIVE_RANGE:
		case MSK_RES_TRM_STALL:
		case MSK_RES_TRM_USER_CALLBACK:
		case MSK_RES_TRM_MIO_NUM_RELAXS:
		case MSK_RES_TRM_MIO_NUM_BRANCHES:
		case MSK_RES_TRM_NUM_MAX_NUM_INT_SOLUTIONS:
		case MSK_RES_TRM_MAX_NUM_SETBACKS:
		case MSK_RES_TRM_NUMERICAL_PROBLEM:
		case MSK_RES_TRM_LOST_RACE:
		case MSK_RES_TRM_INTERNAL:
		case MSK_RES_TRM_INTERNAL_STOP:
		case MSK_RES_TRM_SERVER_MAX_TIME:
		case MSK_RES_TRM_SERVER_MAX_MEMORY:
			return true;
		default:
			return false;
		}
	}

	MSKtask_t makeTask(const std::shared_ptr<MSKenv> &env)
	{
		MSKtask_t task = nullptr;
		checkMosek(MSK_maketask(env.get(), 0, 0, &task), "MSK_maketask");
		checkMosek(MSK_putintparam(task, MSK_IPAR_LOG, 0), "disable log output");
		return task;
	}
}

std::string MosekModel::version()
{
	MSKint32t major = 0, minor = 0, revision = 0;
	checkMosek(MSK_getversion(&major, &minor, &revision), "MSK_getversion");
	return fmt::format("{}.{}.{}", major, minor, revision);
}

MosekModel::MosekModel()
{
	MSKenv_t rawEnv = nullptr;
	checkMosek(MSK_makeenv(&rawEnv, nullptr), "MSK_makeenv");
	env = std::shared_ptr<MSKenv>(rawEnv, [](MSKenv *ownedEnv)
	{
		MSKenv_t handle = ownedEnv;
		MSK_deleteenv(&handle);
	});
	task = makeTask(env);
	checkMosek(MSK_putcallbackfunc(task, &MosekModel::callback, nullptr), "install callback");
}

MosekModel::MosekModel(MSKtask_t _task, const MosekParams &_params, const std::vector<char> &_types,
												  const std::shared_ptr<MSKenv> &_env)
						   : env(_env), task(_task), params(_params), types(_types)
					   {
						   DOMINIQS_ASSERT(env && task);
						   checkMosek(MSK_putcallbackfunc(task, &MosekModel::callback, nullptr), "install callback");
}

MosekModel::~MosekModel()
{
	if (restoreSignalHandler)
		handleCtrlC(false);
	if (task)
		MSK_deletetask(&task);
}

void MosekModel::applyParams() const
{
	checkMosek(MSK_putintparam(task, MSK_IPAR_LOG, params.logging ? 10 : 0), "set logging");
	checkMosek(MSK_putintparam(task, MSK_IPAR_NUM_THREADS, std::max(params.threads, 0)), "set thread count");
	checkMosek(MSK_putintparam(task, MSK_IPAR_MIO_SEED, std::max(params.seed, 0)), "set random seed");
	checkMosek(MSK_putintparam(task, MSK_IPAR_MIO_MAX_NUM_SOLUTIONS, std::max(params.solutionLimit, 1)), "set solution limit");
	checkMosek(MSK_putintparam(task, MSK_IPAR_MIO_MAX_NUM_BRANCHES, std::max(params.nodeLimit, 0)), "set node limit");
	checkMosek(MSK_putintparam(task, MSK_IPAR_SIM_MAX_ITERATIONS, std::max(params.iterLimit, 0)), "set simplex iteration limit");
	checkMosek(MSK_putintparam(task, MSK_IPAR_INTPNT_MAX_ITERATIONS, std::max(params.iterLimit, 0)), "set interior-point iteration limit");
	checkMosek(MSK_putintparam(task, MSK_IPAR_PRESOLVE_USE,
							  params.presolve ? MSK_PRESOLVE_MODE_ON : MSK_PRESOLVE_MODE_OFF), "set presolve mode");
	checkMosek(MSK_putdouparam(task, MSK_DPAR_OPTIMIZER_MAX_TIME,
						   params.timeLimit >= INFBOUND ? MSK_INFINITY : std::max(params.timeLimit, 0.0)), "set time limit");
	checkMosek(MSK_putdouparam(task, MSK_DPAR_BASIS_TOL_X, params.feasibilityTolerance), "set simplex feasibility tolerance");
	checkMosek(MSK_putdouparam(task, MSK_DPAR_INTPNT_TOL_PFEAS, params.feasibilityTolerance), "set interior-point feasibility tolerance");
	checkMosek(MSK_putdouparam(task, MSK_DPAR_MIO_TOL_FEAS, params.integralityTolerance), "set integrality tolerance");
}

int MosekModel::checkRange(int &first, int &last, int size) const
{
	DOMINIQS_ASSERT(size > 0);
	DOMINIQS_ASSERT((first >= 0) && (first < size));
	if (last == -1)
		last = size - 1;
	DOMINIQS_ASSERT((last >= 0) && (last < size));
	DOMINIQS_ASSERT(first <= last);
	return last - first + 1;
}

void MosekModel::invalidateSolution()
{
	lastSolve = LastSolve::None;
	result = SolveResult();
}

void MosekModel::recordResult(LastSolve kind)
{
	lastSolve = kind;
	result = SolveResult();
	result.terminationCode = MSK_RES_OK;
	MSKsolstae solutionStatus = MSK_SOL_STA_UNKNOWN;
	MSKsoltypee solutionType = kind == LastSolve::MIP ? MSK_SOL_ITG : MSK_SOL_ITR;
	MSKrescodee statusCode = MSK_getsolsta(task, solutionType, &solutionStatus);
	if (statusCode == MSK_RES_OK)
		result.solutionStatus = static_cast<int>(solutionStatus);
	if (kind == LastSolve::LP &&
		(statusCode != MSK_RES_OK || !primalFeasibleStatus(result.solutionStatus)))
	{
		MSKsolstae basisStatus = MSK_SOL_STA_UNKNOWN;
		statusCode = MSK_getsolsta(task, MSK_SOL_BAS, &basisStatus);
		if (statusCode == MSK_RES_OK &&
			(result.solutionStatus == MSK_SOL_STA_UNKNOWN || primalFeasibleStatus(static_cast<int>(basisStatus))))
		{
			solutionType = MSK_SOL_BAS;
			result.solutionStatus = static_cast<int>(basisStatus);
		}
	}

	result.hasPoint = kind == LastSolve::MIP
					  ? (result.solutionStatus == MSK_SOL_STA_INTEGER_OPTIMAL ||
						 result.solutionStatus == MSK_SOL_STA_PRIM_FEAS ||
						 result.solutionStatus == MSK_SOL_STA_PRIM_AND_DUAL_FEAS)
					  : primalFeasibleStatus(result.solutionStatus);
	if (ncols() > 0 && result.hasPoint)
	{
		result.x.resize(ncols());
		statusCode = MSK_getxx(task, solutionType, result.x.data());
		if (statusCode != MSK_RES_OK)
		{
			result.hasPoint = false;
			result.x.clear();
		}
	}

	if (kind == LastSolve::LP && ncols() > 0)
	{
		result.reducedCosts.resize(ncols());
		statusCode = MSK_getreducedcosts(task, solutionType, 0, ncols() - 1, result.reducedCosts.data());
		if (statusCode == MSK_RES_OK)
			result.hasReducedCosts = true;
		else if (solutionType != MSK_SOL_BAS)
		{
			solutionType = MSK_SOL_BAS;
			statusCode = MSK_getreducedcosts(task, solutionType, 0, ncols() - 1, result.reducedCosts.data());
			result.hasReducedCosts = statusCode == MSK_RES_OK;
		}
		if (!result.hasReducedCosts)
			result.reducedCosts.clear();
	}

	if (kind == LastSolve::MIP)
		MSK_getdouinf(task, MSK_DINF_MIO_OBJ_BOUND, &result.dualBound);
}

MSKint32t MSKAPI MosekModel::callback(MSKtask_t, MSKuserhandle_t, MSKcallbackcodee, const MSKrealt *, const MSKint32t *, const MSKint64t *)
{
	return MosekModel_UserBreak ? MSK_RES_TRM_USER_CALLBACK : MSK_RES_OK;
}

void MosekModel::setColType(int cidx, char type)
{
	DOMINIQS_ASSERT((type == 'B') || (type == 'I') || (type == 'C'));
	checkMosek(MSK_putvartype(task, cidx, type == 'C' ? MSK_VAR_TYPE_CONT : MSK_VAR_TYPE_INT), "MSK_putvartype");
	types[cidx] = type;
}

void MosekModel::getVector(bool byRow, int index, dominiqs::SparseVector &vec) const
{
	MSKint32t nz = 0;
	if (byRow)
		checkMosek(MSK_getarownumnz(task, index, &nz), "MSK_getarownumnz");
	else
		checkMosek(MSK_getacolnumnz(task, index, &nz), "MSK_getacolnumnz");
	if (nz <= 0)
	{
		vec.clear();
		return;
	}
	std::vector<MSKint32t> indices(nz);
	std::vector<MSKrealt> values(nz);
	if (byRow)
		checkMosek(MSK_getarow(task, index, &nz, indices.data(), values.data()), "MSK_getarow");
	else
		checkMosek(MSK_getacol(task, index, &nz, indices.data(), values.data()), "MSK_getacol");
	vec.resize(nz);
	for (MSKint32t k = 0; k < nz; ++k)
	{
		vec.idx()[k] = static_cast<int>(indices[k]);
		vec.coef()[k] = values[k];
	}
}

void MosekModel::getMatrix(bool byRow, dominiqs::SparseMatrix &matrix) const
{
	const int length = byRow ? nrows() : ncols();
	matrix.k = length;
	matrix.matbeg.assign(length, 0);
	matrix.matind.clear();
	matrix.matval.clear();
	matrix.matind.reserve(nnz());
	matrix.matval.reserve(nnz());
	for (int i = 0; i < length; ++i)
	{
		matrix.matbeg[i] = static_cast<int>(matrix.matind.size());
		dominiqs::SparseVector vector;
		getVector(byRow, i, vector);
		if (vector.size() > 0)
		{
			matrix.matind.insert(matrix.matind.end(), vector.idx(), vector.idx() + vector.size());
			matrix.matval.insert(matrix.matval.end(), vector.coef(), vector.coef() + vector.size());
		}
	}
	matrix.nnz = static_cast<int>(matrix.matind.size());
}

/* Read/Write */
void MosekModel::readModel(const std::string &filename)
{
	MSKtask_t loaded = makeTask(env);
	MSKrescodee code = MSK_readdata(loaded, filename.c_str());
	if (code != MSK_RES_OK)
	{
		MSK_deletetask(&loaded);
		checkMosek(code, "MSK_readdata");
	}
	if (task)
		MSK_deletetask(&task);
	task = loaded;
	checkMosek(MSK_putcallbackfunc(task, &MosekModel::callback, nullptr), "install callback");
	invalidateSolution();
	constraints = nullptr;
	dependency = nullptr;
	types.assign(ncols(), 'C');
	for (int j = 0; j < ncols(); ++j)
	{
		MSKvariabletypee type = MSK_VAR_TYPE_CONT;
		checkMosek(MSK_getvartype(task, j, &type), "MSK_getvartype");
		if (type == MSK_VAR_TYPE_INT)
		{
			double lower = 0.0, upper = 0.0;
			lbs(&lower, j, j);
			ubs(&upper, j, j);
			types[j] = (lower == 0.0 && upper == 1.0) ? 'B' : 'I';
		}
	}
}

void MosekModel::writeModel(const std::string &filename, const std::string &format) const
{
	const std::string target = format.empty() ? filename : filename + "." + format;
	checkMosek(MSK_writedata(task, target.c_str()), "MSK_writedata");
}

void MosekModel::writeSol(const std::string &filename) const
{
	if (!result.hasPoint)
		throw std::runtime_error("MOSEK: cannot write a solution because the last solve has no primal point");
	std::ofstream output(filename.c_str());
	if (!output)
		throw std::runtime_error(fmt::format("MOSEK: cannot write {}", filename));
	std::vector<std::string> names;
	colNames(names);
	output << std::setprecision(17) << "# objective " << objval() << '\n';
	for (int j = 0; j < ncols(); ++j)
		output << names[j] << ' ' << result.x[j] << '\n';
	if (!output)
		throw std::runtime_error(fmt::format("MOSEK: error writing {}", filename));
}

/* Solve */
bool MosekModel::lpopt(char method, bool, bool)
{
	DOMINIQS_ASSERT(task);
	applyParams();
	MSKint32t optimizer = MSK_OPTIMIZER_FREE;
	switch (method)
	{
	case 'S':
		optimizer = MSK_OPTIMIZER_FREE;
		break;
	case 'P':
		optimizer = MSK_OPTIMIZER_PRIMAL_SIMPLEX;
		break;
	case 'D':
		optimizer = MSK_OPTIMIZER_DUAL_SIMPLEX;
		break;
	case 'B':
	case 'A':
		optimizer = MSK_OPTIMIZER_INTPNT;
		break;
	default:
		throw std::runtime_error("MosekModel::lpopt: unexpected LP method");
	}
	checkMosek(MSK_putintparam(task, MSK_IPAR_OPTIMIZER, optimizer), "select LP optimizer");
	const MSKrescodee code = MSK_optimize(task);
	recordResult(LastSolve::LP);
	result.terminationCode = static_cast<int>(code);
	return code == MSK_RES_OK || isMosekTermination(code);
}

int MosekModel::status() const
{
	return result.terminationCode;
}

bool MosekModel::mipopt()
{
	DOMINIQS_ASSERT(task);
	applyParams();
	checkMosek(MSK_putintparam(task, MSK_IPAR_OPTIMIZER, MSK_OPTIMIZER_MIXED_INT), "select MIP optimizer");
	const MSKrescodee code = MSK_optimize(task);
	recordResult(LastSolve::MIP);
	result.terminationCode = static_cast<int>(code);
	return code == MSK_RES_OK || isMosekTermination(code);
}

bool MosekModel::isInfeasibleOrTimeReached()
{
	return lastSolve != LastSolve::None && !result.hasPoint;
}

bool MosekModel::isProvenInfeasible() const
{
	if (lastSolve == LastSolve::None || result.hasPoint)
		return false;
	if (result.solutionStatus == MSK_SOL_STA_PRIM_INFEAS_CER ||
		result.solutionStatus == MSK_SOL_STA_DUAL_INFEAS_CER)
		return true;
	if (lastSolve != LastSolve::MIP)
		return false;

	MSKprostae problemStatus = MSK_PRO_STA_UNKNOWN;
	if (MSK_getprosta(task, MSK_SOL_ITG, &problemStatus) != MSK_RES_OK)
		return false;
	return problemStatus == MSK_PRO_STA_PRIM_INFEAS ||
		   problemStatus == MSK_PRO_STA_PRIM_INFEAS_OR_UNBOUNDED;
}

/* MOSEK does not expose a crush/uncrush mapping through this adapter. */
bool MosekModel::presolve()
{
	static bool warned = false;
	if (!warned)
	{
		consoleWarn("MOSEK: MIP presolve is not exposed by this adapter; running on the original model");
		warned = true;
	}
	return true;
}

void MosekModel::postsolve()
{
}

std::vector<double> MosekModel::postsolveSolution(const std::vector<double> &preX) const
{
	return preX;
}

std::vector<double> MosekModel::presolveSolution(const std::vector<double> &origX) const
{
	return origX;
}

/* Get solution */
double MosekModel::objval() const
{
	if (!result.hasPoint)
		throw std::runtime_error("MOSEK: objective value requested without a primal point");
	double value = objOffset();
	for (int j = 0; j < ncols(); ++j)
	{
		double coefficient = 0.0;
		checkMosek(MSK_getcj(task, j, &coefficient), "MSK_getcj");
		value += coefficient * result.x[j];
	}
	return value;
}

void MosekModel::sol(double *x, int first, int last) const
{
	if (!result.hasPoint)
		throw std::runtime_error("MOSEK: solution requested without a primal point");
	const int count = checkRange(first, last, ncols());
	std::copy(result.x.begin() + first, result.x.begin() + first + count, x);
}

void MosekModel::reduced_costs(double *x, int first, int last) const
{
	if (!result.hasReducedCosts)
		throw std::runtime_error("MOSEK: reduced costs requested without an LP dual solution");
	const int count = checkRange(first, last, ncols());
	std::copy(result.reducedCosts.begin() + first, result.reducedCosts.begin() + first + count, x);
}

bool MosekModel::isPrimalFeas() const
{
	return result.hasPoint;
}

/* Parameters */
void MosekModel::handleCtrlC(bool flag)
{
	if (flag && !restoreSignalHandler)
	{
		MosekModel_UserBreak = 0;
		previousHandler = std::signal(SIGINT, userSignalBreak);
		restoreSignalHandler = previousHandler != SIG_ERR;
	}
	else if (!flag && restoreSignalHandler)
	{
		std::signal(SIGINT, previousHandler);
		previousHandler = nullptr;
		restoreSignalHandler = false;
	}
}

bool MosekModel::aborted() const
{
	return MosekModel_UserBreak != 0;
}

void MosekModel::seed(int value)
{
	params.seed = std::max(value, 0);
}

void MosekModel::logging(bool value)
{
	params.logging = value;
}

int MosekModel::intParam(IntParam which) const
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
	case IntParam::Presolve:
		return params.presolve;
	case IntParam::FeasOptMode:
		return params.feasOptMode;
	case IntParam::Emphasis:
		return params.emphasis;
	case IntParam::PdlpWarmStart:
		return params.pdlpWarmStart;
	}
	throw std::runtime_error("MOSEK: unknown integer parameter");
}

void MosekModel::intParam(IntParam which, int value)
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
	case IntParam::Presolve:
		params.presolve = value;
		break;
	case IntParam::FeasOptMode:
		params.feasOptMode = value;
		break;
	case IntParam::Emphasis:
		params.emphasis = value;
		if (value != 0)
			consoleWarn("MOSEK: feasibility emphasis has no direct equivalent; request is not applied");
		break;
	case IntParam::PdlpWarmStart:
		params.pdlpWarmStart = value;
		break;
	default:
		throw std::runtime_error("MOSEK: unknown integer parameter");
	}
}

double MosekModel::dblParam(DblParam which) const
{
	switch (which)
	{
	case DblParam::TimeLimit:
		return params.timeLimit;
	case DblParam::FeasibilityTolerance:
		return params.feasibilityTolerance;
	case DblParam::IntegralityTolerance:
		return params.integralityTolerance;
	case DblParam::PdlpTolerance:
		return params.pdlpTolerance;
	case DblParam::PdlpToleranceDecreaseFactor:
		return params.pdlpToleranceDecreaseFactor;
	case DblParam::WorkMem:
		return params.workMem;
	}
	throw std::runtime_error("MOSEK: unknown double parameter");
}

void MosekModel::dblParam(DblParam which, double value)
{
	switch (which)
	{
	case DblParam::TimeLimit:
		params.timeLimit = value;
		break;
	case DblParam::FeasibilityTolerance:
		params.feasibilityTolerance = value;
		break;
	case DblParam::IntegralityTolerance:
		params.integralityTolerance = value;
		break;
	case DblParam::PdlpTolerance:
		params.pdlpTolerance = value;
		break;
	case DblParam::PdlpToleranceDecreaseFactor:
		params.pdlpToleranceDecreaseFactor = value;
		break;
	case DblParam::WorkMem:
		params.workMem = value;
		if (value < INFBOUND)
			consoleWarn("MOSEK: WorkMem is not supported by this adapter; request is not applied");
		break;
	default:
		throw std::runtime_error("MOSEK: unknown double parameter");
	}
}

int MosekModel::intAttr(IntAttr which) const
{
	MSKint32t value = 0;
	MSKiinfiteme info = MSK_IINF_INTPNT_ITER;
	switch (which)
	{
	case IntAttr::Nodes:
		info = MSK_IINF_MIO_NUM_BRANCH;
		break;
	case IntAttr::NodesLeft:
		info = MSK_IINF_MIO_NUM_ACTIVE_NODES;
		break;
	case IntAttr::BarrierIterations:
		info = MSK_IINF_INTPNT_ITER;
		break;
	case IntAttr::SimplexIterations:
		info = MSK_IINF_SIM_PRIMAL_ITER;
		break;
	case IntAttr::PDLPIterations:
		return 0;
	}
	if (task)
		MSK_getintinf(task, info, &value);
	return static_cast<int>(value);
}

double MosekModel::dblAttr(DblAttr which) const
{
	if (which != DblAttr::MIPDualBound)
		throw std::runtime_error("MOSEK: unknown double attribute");
	return result.dualBound;
}

void MosekModel::terminationReason(std::string &reason)
{
	if (lastSolve == LastSolve::None)
	{
		reason = "not solved";
		return;
	}
	char text[1024] = {};
	MSKrescodee code = static_cast<MSKrescodee>(result.terminationCode);
	if (MSK_rescodetostr(code, text) != MSK_RES_OK || text[0] == '\0')
		std::snprintf(text, sizeof(text), "MOSEK response code %d", result.terminationCode);
	reason = fmt::format("{} (solution status {})", text, result.solutionStatus);
}

/* Access model data */
int MosekModel::nrows() const
{
	MSKint32t count = 0;
	checkMosek(MSK_getnumcon(task, &count), "MSK_getnumcon");
	return static_cast<int>(count);
}

int MosekModel::ncols() const
{
	MSKint32t count = 0;
	checkMosek(MSK_getnumvar(task, &count), "MSK_getnumvar");
	return static_cast<int>(count);
}

int MosekModel::nnz() const
{
	MSKint32t count = 0;
	checkMosek(MSK_getnumanz(task, &count), "MSK_getnumanz");
	return static_cast<int>(count);
}

double MosekModel::objOffset() const
{
	double offset = 0.0;
	checkMosek(MSK_getcfix(task, &offset), "MSK_getcfix");
	return offset;
}

ObjSense MosekModel::objSense() const
{
	MSKobjsensee sense = MSK_OBJECTIVE_SENSE_MINIMIZE;
	checkMosek(MSK_getobjsense(task, &sense), "MSK_getobjsense");
	return sense == MSK_OBJECTIVE_SENSE_MAXIMIZE ? ObjSense::MAX : ObjSense::MIN;
}

void MosekModel::lbs(double *lbValues, int first, int last) const
{
	const int count = checkRange(first, last, ncols());
	for (int k = 0; k < count; ++k)
	{
		MSKboundkeye key;
		double lower = 0.0, upper = 0.0, mappedLower = 0.0, mappedUpper = 0.0;
		checkMosek(MSK_getvarbound(task, first + k, &key, &lower, &upper), "MSK_getvarbound");
		boundsFromMosek(key, lower, upper, mappedLower, mappedUpper);
		lbValues[k] = mappedLower;
	}
}

void MosekModel::ubs(double *ubValues, int first, int last) const
{
	const int count = checkRange(first, last, ncols());
	for (int k = 0; k < count; ++k)
	{
		MSKboundkeye key;
		double lower = 0.0, upper = 0.0, mappedLower = 0.0, mappedUpper = 0.0;
		checkMosek(MSK_getvarbound(task, first + k, &key, &lower, &upper), "MSK_getvarbound");
		boundsFromMosek(key, lower, upper, mappedLower, mappedUpper);
		ubValues[k] = mappedUpper;
	}
}

void MosekModel::objcoefs(double *obj, int first, int last) const
{
	const int count = checkRange(first, last, ncols());
	for (int k = 0; k < count; ++k)
		checkMosek(MSK_getcj(task, first + k, &obj[k]), "MSK_getcj");
}

void MosekModel::ctypes(char *ctypeValues, int first, int last) const
{
	const int count = checkRange(first, last, ncols());
	std::copy(types.begin() + first, types.begin() + first + count, ctypeValues);
}

void MosekModel::sense(char *senseValues, int first, int last) const
{
	const int count = checkRange(first, last, nrows());
	for (int k = 0; k < count; ++k)
	{
		MSKboundkeye key;
		double lower = 0.0, upper = 0.0, rhsValue = 0.0, rangeValue = 0.0;
		checkMosek(MSK_getconbound(task, first + k, &key, &lower, &upper), "MSK_getconbound");
		boundsFromMosek(key, lower, upper, lower, upper);
		rowFromBounds(lower, upper, senseValues[k], rhsValue, rangeValue);
	}
}

void MosekModel::rhs(double *rhsValues, int first, int last) const
{
	const int count = checkRange(first, last, nrows());
	for (int k = 0; k < count; ++k)
	{
		MSKboundkeye key;
		double lower = 0.0, upper = 0.0, rangeValue = 0.0;
		char rowSense = 0;
		checkMosek(MSK_getconbound(task, first + k, &key, &lower, &upper), "MSK_getconbound");
		boundsFromMosek(key, lower, upper, lower, upper);
		rowFromBounds(lower, upper, rowSense, rhsValues[k], rangeValue);
	}
}

void MosekModel::range(double *rangeValues, int first, int last) const
{
	const int count = checkRange(first, last, nrows());
	for (int k = 0; k < count; ++k)
	{
		MSKboundkeye key;
		double lower = 0.0, upper = 0.0, rhsValue = 0.0;
		char rowSense = 0;
		checkMosek(MSK_getconbound(task, first + k, &key, &lower, &upper), "MSK_getconbound");
		boundsFromMosek(key, lower, upper, lower, upper);
		rowFromBounds(lower, upper, rowSense, rhsValue, rangeValues[k]);
	}
}

void MosekModel::row(int ridx, dominiqs::SparseVector &rowVector, char &rowSense, double &rhsValue, double &rangeValue) const
{
	DOMINIQS_ASSERT(ridx >= 0 && ridx < nrows());
	getVector(true, ridx, rowVector);
	MSKboundkeye key;
	double lower = 0.0, upper = 0.0;
	checkMosek(MSK_getconbound(task, ridx, &key, &lower, &upper), "MSK_getconbound");
	boundsFromMosek(key, lower, upper, lower, upper);
	rowFromBounds(lower, upper, rowSense, rhsValue, rangeValue);
	if (rowSense == 'R')
		rhsValue += rangeValue;
}

void MosekModel::rows(dominiqs::SparseMatrix &matrix) const
{
	getMatrix(true, matrix);
}

void MosekModel::col(int cidx, dominiqs::SparseVector &colVector, char &type, double &lower, double &upper, double &objective) const
{
	DOMINIQS_ASSERT(cidx >= 0 && cidx < ncols());
	getVector(false, cidx, colVector);
	type = types[cidx];
	lbs(&lower, cidx, cidx);
	ubs(&upper, cidx, cidx);
	objcoefs(&objective, cidx, cidx);
}

void MosekModel::cols(dominiqs::SparseMatrix &matrix) const
{
	getMatrix(false, matrix);
}

void MosekModel::colNames(std::vector<std::string> &names, int first, int last) const
{
	const int count = checkRange(first, last, ncols());
	names.clear();
	names.reserve(count);
	for (int j = first; j <= last; ++j)
	{
		char name[1024] = {};
		if (MSK_getvarname(task, j, sizeof(name), name) == MSK_RES_OK && name[0] != '\0')
			names.emplace_back(name);
		else
			names.emplace_back(fmt::format("C{}", j));
	}
}

void MosekModel::rowNames(std::vector<std::string> &names, int first, int last) const
{
	const int count = checkRange(first, last, nrows());
	names.clear();
	names.reserve(count);
	for (int i = first; i <= last; ++i)
	{
		char name[1024] = {};
		if (MSK_getconname(task, i, sizeof(name), name) == MSK_RES_OK && name[0] != '\0')
			names.emplace_back(name);
		else
			names.emplace_back(fmt::format("R{}", i));
	}
}

/* Data modifications */
void MosekModel::addEmptyCol(const std::string &name, char ctypeValue, double lower, double upper, double objective)
{
	addCol(name, nullptr, nullptr, 0, ctypeValue, lower, upper, objective);
}

void MosekModel::addCol(const std::string &name, const int *indices, const double *values, int count,
						char ctypeValue, double lower, double upper, double objective)
{
	DOMINIQS_ASSERT((ctypeValue == 'B') || (ctypeValue == 'I') || (ctypeValue == 'C'));
	count = std::max(count, 0);
	checkMosek(MSK_appendvars(task, 1), "MSK_appendvars");
	const int j = ncols() - 1;
	MSKboundkeye key;
	double mosekLower = 0.0, mosekUpper = 0.0;
	boundsToMosek(lower, upper, key, mosekLower, mosekUpper);
	checkMosek(MSK_putvarbound(task, j, key, mosekLower, mosekUpper), "MSK_putvarbound");
	checkMosek(MSK_putcj(task, j, objective), "MSK_putcj");
	checkMosek(MSK_putvarname(task, j, name.empty() ? fmt::format("C{}", j).c_str() : name.c_str()), "MSK_putvarname");
	if (ctypeValue != 'C')
		checkMosek(MSK_putvartype(task, j, MSK_VAR_TYPE_INT), "MSK_putvartype");
	for (int k = 0; k < count; ++k)
		checkMosek(MSK_putaij(task, indices[k], j, values[k]), "MSK_putaij");
	types.push_back(ctypeValue);
	invalidateSolution();
}

void MosekModel::addRow(const std::string &name, const int *indices, const double *values, int count,
						char rowSense, double rhsValue, double rangeValue)
{
	double lower = 0.0, upper = 0.0;
	if (!boundsFromRow(rowSense, rhsValue, rangeValue, lower, upper))
		throw std::runtime_error(fmt::format("MosekModel::addRow: unsupported sense '{}'", rowSense));
	count = std::max(count, 0);
	checkMosek(MSK_appendcons(task, 1), "MSK_appendcons");
	const int i = nrows() - 1;
	MSKboundkeye key;
	double mosekLower = 0.0, mosekUpper = 0.0;
	boundsToMosek(lower, upper, key, mosekLower, mosekUpper);
	checkMosek(MSK_putconbound(task, i, key, mosekLower, mosekUpper), "MSK_putconbound");
	checkMosek(MSK_putconname(task, i, name.empty() ? fmt::format("R{}", i).c_str() : name.c_str()), "MSK_putconname");
	for (int k = 0; k < count; ++k)
		checkMosek(MSK_putaij(task, i, indices[k], values[k]), "MSK_putaij");
	invalidateSolution();
}

void MosekModel::delRow(int ridx)
{
	delRows(ridx, ridx);
}

void MosekModel::delCol(int cidx)
{
	delCols(cidx, cidx);
}

void MosekModel::delRows(int first, int last)
{
	const int count = checkRange(first, last, nrows());
	std::vector<MSKint32t> subset(count);
	for (int k = 0; k < count; ++k)
		subset[k] = first + k;
	checkMosek(MSK_removecons(task, count, subset.data()), "MSK_removecons");
	invalidateSolution();
}

void MosekModel::delCols(int first, int last)
{
	const int count = checkRange(first, last, ncols());
	std::vector<MSKint32t> subset(count);
	for (int k = 0; k < count; ++k)
		subset[k] = first + k;
	checkMosek(MSK_removevars(task, count, subset.data()), "MSK_removevars");
	types.erase(types.begin() + first, types.begin() + last + 1);
	invalidateSolution();
}

void MosekModel::objSense(ObjSense objectiveSense)
{
	checkMosek(MSK_putobjsense(task, objectiveSense == ObjSense::MIN ? MSK_OBJECTIVE_SENSE_MINIMIZE : MSK_OBJECTIVE_SENSE_MAXIMIZE), "MSK_putobjsense");
}

void MosekModel::objOffset(double value)
{
	checkMosek(MSK_putcfix(task, value), "MSK_putcfix");
}

void MosekModel::lb(int cidx, double value)
{
	double upper = 0.0;
	ubs(&upper, cidx, cidx);
	MSKboundkeye key;
	double lowerMosek = 0.0, upperMosek = 0.0;
	boundsToMosek(value, upper, key, lowerMosek, upperMosek);
	checkMosek(MSK_putvarbound(task, cidx, key, lowerMosek, upperMosek), "MSK_putvarbound");
}

void MosekModel::lbs(int count, const int *cols, const double *values)
{
	for (int k = 0; k < count; ++k)
		lb(cols[k], values[k]);
}

void MosekModel::ub(int cidx, double value)
{
	double lower = 0.0;
	lbs(&lower, cidx, cidx);
	MSKboundkeye key;
	double lowerMosek = 0.0, upperMosek = 0.0;
	boundsToMosek(lower, value, key, lowerMosek, upperMosek);
	checkMosek(MSK_putvarbound(task, cidx, key, lowerMosek, upperMosek), "MSK_putvarbound");
}

void MosekModel::ubs(int count, const int *cols, const double *values)
{
	for (int k = 0; k < count; ++k)
		ub(cols[k], values[k]);
}

void MosekModel::fixCol(int cidx, double value)
{
	MSKboundkeye key;
	double lower = 0.0, upper = 0.0;
	boundsToMosek(value, value, key, lower, upper);
	checkMosek(MSK_putvarbound(task, cidx, key, lower, upper), "MSK_putvarbound");
}

void MosekModel::objcoef(int cidx, double value)
{
	checkMosek(MSK_putcj(task, cidx, value), "MSK_putcj");
}

void MosekModel::objcoefs(int count, const int *cols, const double *values)
{
	for (int k = 0; k < count; ++k)
		objcoef(cols[k], values[k]);
}

void MosekModel::ctype(int cidx, char value)
{
	setColType(cidx, value);
}

void MosekModel::ctypes(int count, const int *cols, const char *values)
{
	for (int k = 0; k < count; ++k)
		setColType(cols[k], values[k]);
}

void MosekModel::switchToLP()
{
	for (int j = 0; j < ncols(); ++j)
		if (types[j] != 'C')
			setColType(j, 'C');
}

void MosekModel::switchToMIP()
{
}

void MosekModel::updateModelVarBounds(std::optional<boost::dynamic_bitset<>> entering,
									  std::optional<boost::dynamic_bitset<>> leaving)
{
	if (entering)
		for (auto j = entering->find_first(); j != boost::dynamic_bitset<>::npos; j = entering->find_next(j))
			ub(static_cast<int>(j), 1.0);
	if (leaving)
		for (auto j = leaving->find_first(); j != boost::dynamic_bitset<>::npos; j = leaving->find_next(j))
			ub(static_cast<int>(j), 0.0);
}

void MosekModel::findSetOfConflictingVariables(boost::dynamic_bitset<> inactiveBinaryVars,
											 std::vector<int> &conflictingConstraints,
											 std::vector<int> &conflictingVars,
											 bool optimizeSet, double timeLimit)
{
	conflictingVars.clear();
	conflictingConstraints.clear();
	if (!optimizeSet)
		throw std::runtime_error("MOSEK: conflict refinement (optimize_set=false) is not implemented by this adapter");
	if (params.feasOptMode != 0)
		consoleWarn("MOSEK: kernel repair supports only FeasOpt MIN_SUM; using MIN_SUM mode");
	dblParam(DblParam::TimeLimit, timeLimit);
	feasOptMinSumByLP(*this, inactiveBinaryVars, conflictingConstraints, conflictingVars);
}

/* Private interface */
MosekModel *MosekModel::clone_impl() const
{
	MSKtask_t copy = nullptr;
	checkMosek(MSK_clonetask(task, &copy), "MSK_clonetask");
	return new MosekModel(copy, params, types, env);
}

MosekModel *MosekModel::presolvedmodel_impl() const
{
	return nullptr;
}
