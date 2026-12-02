/**
 * @file fj_heuristic.cpp
 * @brief Feasibility Jump adapter + factory registration
 *
 * See docs/spec-fj-heuristic.md and include/kernelpump/fj_heuristic.h.
 */

#include <algorithm>
#include <chrono>
#include <climits>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include <fmt/format.h>
#include <utils/consolelog.h>
#include <utils/fileconfig.h>
#include <utils/floats.h>

#include "kernelpump/fj_heuristic.h"

/* The vendored header declares global, unscoped names (Equal, Integer, Terminate, Constraint, ...).
 * `Constraint` collides with dominiqs::Constraint, which mipmodel.h pulls into the global namespace
 * with a using-directive, so the header goes into its own namespace. Every standard header it
 * includes is included first, here, so the nested #includes are no-ops and nothing from the
 * standard library lands in namespace fj. Include it from no other file
 * (extern/feasibilityjump/README.md). */
#include <cassert>
#include <cstdio>
#include <functional>
#include <numeric>
#include <random>
namespace fj
{
#include "feasibilityjump.hh"
} // namespace fj

using namespace dominiqs;

namespace
{
	/* The FJ driver's stagnation limit (xpress_fj.cc, maxEffort). Spec section 4.1. */
	const double K_FJ_DEFAULT_MAX_EFFORT_NO_IMPR = 1e8;
	/* Tolerance for accepting an FJ point as integer and within the caller's bounds. Matches
	 * isSolutionFeasible()'s default row tolerance (dominiqs::defaultEPS). */
	const double K_FJ_ACCEPT_EPS = 1e-6;

	/* Restores the Ctrl-C handler however run() exits. */
	struct CtrlCGuard
	{
		MIPModelPtr m;
		explicit CtrlCGuard(MIPModelPtr model) : m(std::move(model)) { m->handleCtrlC(true); }
		~CtrlCGuard() { m->handleCtrlC(false); }
	};

	const char *stopName(FjStop s)
	{
		switch (s)
		{
		case FjStop::None:
			return "none";
		case FjStop::Solution:
			return "solution";
		case FjStop::TimeLimit:
			return "timeLimit";
		case FjStop::Stagnation:
			return "stagnation";
		case FjStop::EffortLimit:
			return "effortLimit";
		case FjStop::Aborted:
			return "aborted";
		}
		return "?";
	}
} // namespace

namespace dominiqs
{

	/* ============================================================================================
	 * configuration
	 * ============================================================================================ */

	void FeasibilityJumpHeuristic::readConfig()
	{
		max_effort_no_impr_ = gConfig().get("fj.maxEffortNoImpr", K_FJ_DEFAULT_MAX_EFFORT_NO_IMPR);
		max_effort_ = gConfig().get("fj.maxEffort", 0.0);
		weight_update_decay_ = gConfig().get("fj.weightUpdateDecay", 1.0);
		restarts_ = gConfig().get("fj.restarts", true);
		time_slices_ = gConfig().get("fj.timeSlices", 1);
		improve_ = gConfig().get("fj.improve", false);
		relax_continuous_ = gConfig().get("fj.relaxContinuous", 0);
		verbosity_ = gConfig().get("fj.verbosity", 0);
		callback_effort_ = gConfig().get<int64_t>("fj.callbackEffort", 500000);
#ifdef SILENT_EXEC
		verbosity_ = 0; // spec section 4.1: forced to 0 in silent builds
#endif
		mip_presolve_ = gConfig().get("mipPresolve", true);
		global_time_limit_ = gConfig().get("timeLimit", 1e20);
		seed_ = gConfig().get<uint64_t>("seed", 0);

		/* No objective key of its own: the same keys, with the same precedence, as FP's initial LP
		 * and submip, so KP-/KP+ mean the same whichever heuristic runs inside them (section 4.2). */
		force_null_obj_ = gConfig().get("fp.forceNullObjectiveInitialLP", false);
		force_sum_vars_obj_ = gConfig().get("fp.forceSumVarsObjectiveInitialLP", false);
		force_sum_vars_obj_max_sense_ = gConfig().get("fp.forceSumVarsObjectiveInitialLPMaxSense", false);
		reverse_obj_ = gConfig().get("fp.reverseObjectiveFunction", false);

		consoleInfo("[config fj]");
		consoleLog("fj.maxEffortNoImpr = {}", max_effort_no_impr_);
		consoleLog("fj.maxEffort = {}", max_effort_);
		consoleLog("fj.weightUpdateDecay = {}", weight_update_decay_);
		consoleLog("fj.restarts = {}", restarts_);
		consoleLog("fj.timeSlices = {}", time_slices_);
		consoleLog("fj.improve = {}", improve_);
		consoleLog("fj.relaxContinuous = {}", relax_continuous_);
		consoleLog("objective = {}{}", force_null_obj_ ? "null"
									   : force_sum_vars_obj_
											 ? (force_sum_vars_obj_max_sense_ ? "sumBinaries/MAX" : "sumBinaries/MIN")
											 : "original",
				   reverse_obj_ ? " (sense reversed)" : "");
	}

	void FeasibilityJumpHeuristic::validateConfig(bool drivenByKernelPump) const
	{
		const double noImpr = gConfig().get("fj.maxEffortNoImpr", K_FJ_DEFAULT_MAX_EFFORT_NO_IMPR);
		if (!(noImpr > 0.0))
			throw std::runtime_error(fmt::format("fj.maxEffortNoImpr must be > 0 (got {})", noImpr));

		const double maxEffort = gConfig().get("fj.maxEffort", 0.0);
		if (maxEffort < 0.0)
			throw std::runtime_error(fmt::format("fj.maxEffort must be >= 0, 0 meaning no cap (got {})", maxEffort));

		const double decay = gConfig().get("fj.weightUpdateDecay", 1.0);
		if (!(decay > 0.0 && decay <= 1.0))
			throw std::runtime_error(fmt::format("fj.weightUpdateDecay must be in (0, 1] (got {})", decay));

		const int slices = gConfig().get("fj.timeSlices", 1);
		if (slices < 1)
			throw std::runtime_error(fmt::format("fj.timeSlices must be >= 1 (got {})", slices));
		/* The slices reproduce KP's restart schedule WITHOUT its decomposition (the RQ3 control,
		 * section 5.3). Inside KP they would compound with the buckets and measure nothing. */
		if (drivenByKernelPump && slices != 1)
			throw std::runtime_error(fmt::format(
				"fj.timeSlices={} is for method=fj only: under kp.heuristic=fj every bucket already "
				"restarts FJ, so the slices would compound with the buckets",
				slices));

		const int relax = gConfig().get("fj.relaxContinuous", 0);
		if (relax != 0 && relax != 1)
			throw std::runtime_error(fmt::format("fj.relaxContinuous must be 0 or 1 (got {})", relax));

		const int64_t cbEffort = gConfig().get<int64_t>("fj.callbackEffort", 500000);
		if (cbEffort <= 0)
			throw std::runtime_error(fmt::format("fj.callbackEffort must be > 0 (got {})", cbEffort));
	}

	/* ============================================================================================
	 * building blocks
	 * ============================================================================================ */

	std::vector<double> FeasibilityJumpHeuristic::objectiveCoefficients(const MIPModelI &model,
																		bool forceNull,
																		bool forceSumVars,
																		bool sumVarsMaxSense,
																		bool reverseSense)
	{
		const int n = model.ncols();
		std::vector<double> c(n, 0.0);
		if (n == 0)
			return c;

		/* The same if / else-if chain as FeasibilityPump::solveInitialLP, deliberately NOT merged:
		 * null wins over sum-of-binaries when both are set. Merging these branches in submip
		 * silently inverted that precedence. FJ minimises, so a MAX sense becomes a sign flip. */
		if (forceNull)
		{
			// all zeros
		}
		else if (forceSumVars)
		{
			std::vector<char> t(n);
			model.ctypes(&t[0]);
			for (int j = 0; j < n; ++j)
				if (t[j] == 'B')
					c[j] = sumVarsMaxSense ? -1.0 : 1.0;
		}
		else
		{
			model.objcoefs(&c[0]);
			if (model.objSense() == ObjSense::MAX)
				for (auto &v : c)
					v = -v;
		}

		if (reverseSense) // applied last, on top of whatever sense is in force
			for (auto &v : c)
				v = -v;

		/* -0.0 is harmless, but keep the vector clean for the tests' exact comparisons */
		for (auto &v : c)
			if (v == 0.0)
				v = 0.0;
		return c;
	}

	FjProblem FeasibilityJumpHeuristic::buildProblem(const MIPModelI &model, const std::vector<double> &objMin)
	{
		FjProblem p;
		const int n = model.ncols();
		const int m = model.nrows();
		DOMINIQS_ASSERT((int)objMin.size() == n);

		p.isInteger.assign(n, false);
		p.lb.assign(n, 0.0);
		p.ub.assign(n, 0.0);
		p.obj = objMin;
		if (n > 0)
		{
			std::vector<char> t(n);
			model.ctypes(&t[0]);
			model.lbs(&p.lb[0]);
			model.ubs(&p.ub[0]);
			for (int j = 0; j < n; ++j)
			{
				p.isInteger[j] = (t[j] == 'B' || t[j] == 'I');
				/* Infinite bounds (1e20 on CPLEX, 1e100 on Gurobi) are normalised to +-INFBOUND, NOT
				 * passed as +-inf: JumpMove::updateValue starts its sweep at lb, and an infinite lb
				 * makes it compute inf - inf = NaN. +-1e20 is also what the reference was tested
				 * with, since Xpress uses it for infinity. The start point is set by the adapter,
				 * never left at lb (section 3.5). */
				if (p.lb[j] <= -INFBOUND)
				{
					p.lb[j] = -INFBOUND;
					++p.numInfiniteBounds;
				}
				if (p.ub[j] >= INFBOUND)
				{
					p.ub[j] = INFBOUND;
					++p.numInfiniteBounds;
				}
				/* FJ uses the bounds themselves as candidate jump values, so an integer column
				 * must have integral bounds. */
				if (p.isInteger[j])
				{
					if (p.lb[j] > -INFBOUND)
						p.lb[j] = std::ceil(p.lb[j] - 1e-9);
					if (p.ub[j] < INFBOUND)
						p.ub[j] = std::floor(p.ub[j] + 1e-9);
				}
			}
		}

		/* Read the matrix in bulk. Never call model.row(i) in a loop: CPLEX stores the matrix by
		 * column, so each single-row CPXgetrows scans the whole matrix and m calls cost O(m * nnz),
		 * which took close to an hour on R-STOP-DP instances before FJ made a single move. */
		SparseMatrix mat;
		std::vector<char> senses(m);
		std::vector<double> rhss(m), rngs(m);
		if (m > 0)
		{
			model.rows(mat);
			model.sense(senses.data());
			model.rhs(rhss.data());
			model.range(rngs.data());
		}
		for (int i = 0; i < m; ++i)
		{
			const char sense = senses[i];
			const double rng = rngs[i];
			/* MIPModelI::row() convention, applied here by hand: for a range row the backend's
			 * rhs/range give [rhs, rhs + rng] (CPLEX), and row() reports rhs + rng instead, so that
			 * the expression lies in [rhs - rng, rhs] (src/cpxmodel.cpp, CPXModel::row). */
			const double rhs = (sense == 'R') ? rhss[i] + rng : rhss[i];
			const int beg = mat.matbeg[i];
			const int end = (i + 1 < m) ? mat.matbeg[i + 1] : mat.nnz;

			FjProblem::Row r;
			r.idx.reserve(end - beg);
			r.coef.reserve(end - beg);
			for (int k = beg; k < end; ++k)
			{
				/* the header divides by every coefficient (JumpMove::updateValue) */
				if (mat.matval[k] == 0.0)
				{
					++p.numZeroCoefsDropped;
					continue;
				}
				r.idx.push_back(mat.matind[k]);
				r.coef.push_back(mat.matval[k]);
			}

			switch (sense)
			{
			case 'L':
			case 'G':
			case 'E':
				r.sense = sense;
				r.rhs = rhs;
				p.rows.push_back(std::move(r));
				break;
			case 'R':
			{
				/* MIPModelI::row() convention: the expression lies in [rhs - rng, rhs], rng >= 0
				 * (src/cpxmodel.cpp, CPXModel::row). FJ has no range rows, so split it. */
				if (rng < 0.0)
					throw std::runtime_error(fmt::format("fj: row {} is a range row with negative range {}", i, rng));
				FjProblem::Row lo = r;
				lo.sense = 'G';
				lo.rhs = rhs - rng;
				r.sense = 'L';
				r.rhs = rhs;
				p.rows.push_back(std::move(lo));
				p.rows.push_back(std::move(r));
				++p.numRangeRowsSplit;
				break;
			}
			case 'N':
				break; // free row: no constraint
			default:
				throw std::runtime_error(fmt::format("fj: row {} has unsupported sense '{}'", i, sense));
			}
		}
		return p;
	}

	std::vector<double> FeasibilityJumpHeuristic::defaultStart(const FjProblem &p)
	{
		const int n = p.ncols();
		std::vector<double> x(n, 0.0);
		for (int j = 0; j < n; ++j)
		{
			// the value closest to 0 within [lb, ub]; all-zeros for binaries
			if (p.lb[j] > 0.0)
				x[j] = p.lb[j];
			else if (p.ub[j] < 0.0)
				x[j] = p.ub[j];
		}
		return x;
	}

	std::vector<double> FeasibilityJumpHeuristic::projectStart(const FjProblem &p, const std::vector<double> &in)
	{
		std::vector<double> x = defaultStart(p);
		if ((int)in.size() != p.ncols())
			return x;
		for (int j = 0; j < p.ncols(); ++j)
		{
			double v = in[j];
			if (!std::isfinite(v))
				continue; // keep the default for this column
			if (p.isInteger[j])
				v = std::round(v);
			/* bounds change between buckets and the header copies the start in unchecked */
			if (p.lb[j] <= p.ub[j])
				v = std::min(std::max(v, p.lb[j]), p.ub[j]);
			else
				v = p.lb[j];
			x[j] = v;
		}
		return x;
	}

	double FeasibilityJumpHeuristic::totalViolation(MIPModelI &model, const std::vector<double> &x)
	{
		if ((int)x.size() != model.ncols())
			return INFBOUND;
		double total = 0.0;
		const auto &rows = *(model.rows());
		for (const auto &c : rows)
		{
			if (c->sense == 'N')
				continue;
			total += std::max(0.0, c->violation(&x[0]));
		}
		return total;
	}

	/* ============================================================================================
	 * lifecycle
	 * ============================================================================================ */

	bool FeasibilityJumpHeuristic::init(MIPModelPtr model, const std::vector<char> &ctype)
	{
		DOMINIQS_ASSERT(model);
		consoleInfo("[fjInit]");

		original_model_ = model;
		model_.reset();
		has_presolve_ = false;
		found_solution_ = false;
		solution_.clear();
		primal_bound_ = INFBOUND;

		consoleLog("fjProblem: #rows={} #cols={} #nnz={}",
				   original_model_->nrows(), original_model_->ncols(), original_model_->nnz());

		/* Presolve exactly as FeasibilityPump::init does (section 3.4). FJ only READS the working
		 * model, so where FP clones the original we can use it directly. */
		if (mip_presolve_)
		{
			original_model_->dblParam(DblParam::TimeLimit, global_time_limit_);
			if (!original_model_->presolve())
			{
				consoleLog("fjPresolvedProblem: MIP infeasible");
				return false;
			}
			auto pre = original_model_->presolvedModel();
			if (!pre)
			{
				consoleLog("fjPresolvedProblem: no reductions");
				model_ = original_model_;
			}
			else if (pre->nrows() > 0)
			{
				has_presolve_ = true;
				model_ = MIPModelPtr(std::move(pre));
				consoleLog("fjPresolvedProblem: #rows={} #cols={} #nnz={}",
						   model_->nrows(), model_->ncols(), model_->nnz());
			}
			else
			{
				consoleWarn("Solved in presolve (yields empty presolved problem). Presolve undone.");
				model_ = original_model_;
			}
		}
		else
			model_ = original_model_;

		if (!ctype.empty())
		{
			DOMINIQS_ASSERT((int)ctype.size() == model_->ncols());
			if (model_ == original_model_)
				model_ = original_model_->clone(); // never retype the caller's model
			for (int j = 0; j < (int)ctype.size(); ++j)
				model_->ctype(j, ctype[j]);
		}
		return true;
	}

	std::vector<double> FeasibilityJumpHeuristic::toCaller(const std::vector<double> &workX) const
	{
		return has_presolve_ ? original_model_->postsolveSolution(workX) : workX;
	}

	std::vector<double> FeasibilityJumpHeuristic::toWorking(const std::vector<double> &callerX) const
	{
		return has_presolve_ ? original_model_->presolveSolution(callerX) : callerX;
	}

	bool FeasibilityJumpHeuristic::acceptSolution(const std::vector<double> &x) const
	{
		const int n = original_model_->ncols();
		if ((int)x.size() != n)
			return false;
		if (n > 0)
		{
			std::vector<char> t(n);
			std::vector<double> lb(n), ub(n);
			original_model_->ctypes(&t[0]);
			original_model_->lbs(&lb[0]);
			original_model_->ubs(&ub[0]);
			for (int j = 0; j < n; ++j)
			{
				if (!std::isfinite(x[j]))
					return false;
				if (x[j] < lb[j] - K_FJ_ACCEPT_EPS || x[j] > ub[j] + K_FJ_ACCEPT_EPS)
					return false;
				if ((t[j] == 'B' || t[j] == 'I') && std::fabs(x[j] - std::round(x[j])) > K_FJ_ACCEPT_EPS)
					return false;
			}
		}
		/* the same row check main.cpp and submip rely on; FJ's own tolerance is 1e-5 */
		return original_model_->isSolutionFeasible(x);
	}

	double FeasibilityJumpHeuristic::originalObjective(const std::vector<double> &x) const
	{
		const int n = original_model_->ncols();
		double v = original_model_->objOffset();
		if (n == 0)
			return v;
		std::vector<double> c(n);
		original_model_->objcoefs(&c[0]);
		for (int j = 0; j < n; ++j)
			v += c[j] * x[j];
		return v;
	}

	int FeasibilityJumpHeuristic::nextSeed()
	{
		/* A new seed for every FJ solver run (restarts, slices, buckets), derived from the global
		 * `seed`; the counter carries over between invocations so no two runs of one KP run share
		 * a seed. */
		const uint64_t v = seed_ + 1000003ULL * seed_counter_++;
		return static_cast<int>(v % 2147483647ULL);
	}

	int FeasibilityJumpHeuristic::getIterations() const
	{
		return static_cast<int>(std::min<int64_t>(total_moves_, INT_MAX));
	}

	void FeasibilityJumpHeuristic::getSolution(std::vector<double> &x) const
	{
		DOMINIQS_ASSERT(found_solution_);
		x = solution_;
	}

	/* ============================================================================================
	 * run
	 * ============================================================================================ */

	HeuristicOutcome FeasibilityJumpHeuristic::run(double timeLimit, const HeuristicStart &start,
												   bool stopOnNoImprovement)
	{
		DOMINIQS_ASSERT(model_ && original_model_);
		HeuristicOutcome outcome;

		found_solution_ = false;
		solution_.clear();
		primal_bound_ = INFBOUND;
		closest_dist_ = INFBOUND;
		closest_frac_.clear();
		stats_ = CallStats();

		const auto t0 = std::chrono::steady_clock::now();
		auto elapsed = [&t0]() {
			return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
		};

		problem_ = buildProblem(*model_, objectiveCoefficients(*model_, force_null_obj_, force_sum_vars_obj_,
															   force_sum_vars_obj_max_sense_, reverse_obj_));
		const int n = problem_.ncols();
		consoleLog("fj: #cols={} #rows={} (range rows split={}, zero coefs dropped={}, infinite bounds={})",
				   n, problem_.rows.size(), problem_.numRangeRowsSplit, problem_.numZeroCoefsDropped,
				   problem_.numInfiniteBounds);
		if (n == 0)
		{
			consoleWarn("fj: empty model, nothing to search");
			return outcome; // {false, false}
		}

		/* Start point (section 3.5): the value closest to 0, or the driver's warm start mapped
		 * into the working space and projected onto the CURRENT bounds. */
		std::vector<double> x0 = start.empty() ? defaultStart(problem_) : projectStart(problem_, toWorking(start.frac));
		stats_.firstStart = x0;

		CtrlCGuard ctrlc(original_model_);

		std::vector<double> closestWork = x0; // least-violated point of this invocation, working space
		double closestViol = std::numeric_limits<double>::infinity();
		std::vector<double> bestFeasWork; // last accepted solution, working space
		bool aborted = false;
		int64_t effortUsed = 0;

		const int slices = std::max(1, time_slices_);
		bool done = (timeLimit <= 0.0);
		for (int s = 0; s < slices && !done; ++s)
		{
			const double sliceEnd = (s == slices - 1) ? timeLimit : timeLimit * (s + 1) / slices;
			if (elapsed() >= sliceEnd)
				continue;
			++stats_.slicesUsed;

			bool firstRunOfCall = (stats_.solverRuns == 0);
			bool sliceOver = false;
			while (!done && !sliceOver)
			{
				/* every run after the first is warm-started from the best point so far: the best
				 * solution in improvement mode, otherwise the least-violated point */
				if (!firstRunOfCall)
					x0 = found_solution_ ? bestFeasWork : closestWork;
				firstRunOfCall = false;

				const int fjSeed = nextSeed();
				stats_.seeds.push_back(fjSeed);

				fj::FeasibilityJumpSolver solver(fjSeed, verbosity_, weight_update_decay_);
				for (int j = 0; j < n; ++j)
					solver.addVar(problem_.isInteger[j] ? fj::VarType::Integer : fj::VarType::Continuous,
								  problem_.lb[j], problem_.ub[j], problem_.obj[j]);
				for (auto &r : problem_.rows)
				{
					const fj::RowType rt = (r.sense == 'L') ? fj::RowType::Lte
										   : (r.sense == 'G') ? fj::RowType::Gte
															  : fj::RowType::Equal;
					solver.addConstraint(rt, r.rhs, (int)r.idx.size(), r.idx.data(), r.coef.data(),
										 relax_continuous_);
				}
				solver.setCallbackEffort((size_t)callback_effort_);
				if (max_effort_ > 0.0)
				{
					const double remaining = max_effort_ - (double)effortUsed;
					if (remaining < 1.0)
					{
						stats_.lastStop = FjStop::EffortLimit;
						break;
					}
					solver.setMaxTotalEffort((size_t)remaining);
				}

				FjStop stop = FjStop::None;
				auto callback = [&](fj::FJStatus st) -> fj::CallbackControlFlow {
					if (st.solution)
					{
						std::vector<double> w(st.solution, st.solution + st.numVars);
						std::vector<double> cx = toCaller(w);
						if (acceptSolution(cx))
						{
							found_solution_ = true;
							bestFeasWork = w;
							solution_ = cx;
							primal_bound_ = originalObjective(cx);
							if (!improve_)
							{
								stop = FjStop::Solution;
								return fj::CallbackControlFlow::Terminate;
							}
						}
						else
						{
							++stats_.rowCheckMismatches;
							consoleWarn("fj: a point FJ considers feasible fails the row check "
										"(tolerance mismatch); ignoring it");
						}
					}
					if (original_model_->aborted())
					{
						stop = FjStop::Aborted;
						return fj::CallbackControlFlow::Terminate;
					}
					if (elapsed() >= sliceEnd)
					{
						stop = FjStop::TimeLimit;
						return fj::CallbackControlFlow::Terminate;
					}
					/* with restarts off and no early stop, the stagnated run simply continues */
					if ((double)st.effortSinceLastImprovement > max_effort_no_impr_ &&
						(stopOnNoImprovement || restarts_))
					{
						stop = FjStop::Stagnation;
						return fj::CallbackControlFlow::Terminate;
					}
					return fj::CallbackControlFlow::Continue;
				};

				solver.solve(x0.data(), callback);
				if (stop == FjStop::None && solver.effortLimitReached())
					stop = FjStop::EffortLimit;

				++stats_.solverRuns;
				effortUsed += (int64_t)solver.getTotalEffort();
				stats_.moves += (int64_t)solver.getNumMoves();
				if (solver.getBestViolation() < closestViol)
				{
					closestViol = solver.getBestViolation();
					closestWork = solver.getBestViolationAssignment();
				}
				stats_.lastStop = stop;

				switch (stop)
				{
				case FjStop::TimeLimit:
					sliceOver = true; // a later slice may still run
					break;
				case FjStop::Stagnation:
					if (!stopOnNoImprovement && restarts_)
					{
						++stats_.restarts;
						continue; // fresh seed, fresh weights, warm start from the best point
					}
					done = true;
					break;
				case FjStop::Aborted:
					aborted = true;
					done = true;
					break;
				default: // Solution, EffortLimit, or solve() returned on its own
					done = true;
					break;
				}
			}
			if (stats_.lastStop == FjStop::EffortLimit)
				done = true;
		}

		total_moves_ += stats_.moves;
		stats_.elapsed = elapsed();

		/* Map the outcome (section 3.7). FJ cannot prove infeasibility, so progressed == false is
		 * reserved for "could not search at all" (empty model, Ctrl-C). */
		if (found_solution_)
		{
			closest_frac_ = solution_;
			closest_dist_ = 0.0;
			outcome.foundSolution = true;
			outcome.progressed = true;
		}
		else
		{
			closest_frac_ = toCaller(closestWork);
			closest_dist_ = totalViolation(*original_model_, closest_frac_);
			outcome.progressed = !aborted;
		}

		consoleLog("fj: stop={} runs={} restarts={} slices={} moves={} effort={} found={} closestViolation={} "
				   "rowCheckMismatches={} time={:.2f}/{:.2f}",
				   stopName(stats_.lastStop), stats_.solverRuns, stats_.restarts, stats_.slicesUsed,
				   stats_.moves, effortUsed, found_solution_, closest_dist_, stats_.rowCheckMismatches,
				   stats_.elapsed, timeLimit);
		return outcome;
	}

} // namespace dominiqs

// auto registration

class FJ_FACTORY_RECORDER
{
public:
	FJ_FACTORY_RECORDER()
	{
#ifndef SILENT_EXEC
		std::cout << "Registering FeasibilityJumpHeuristic...";
#endif //< SILENT_EXEC
		HeuristicsFactory::getInstance().registerClass<FeasibilityJumpHeuristic>("fj");
#ifndef SILENT_EXEC
		std::cout << "done" << std::endl;
#endif //< SILENT_EXEC
	}
};

FJ_FACTORY_RECORDER my_fj_factory_recorder;
