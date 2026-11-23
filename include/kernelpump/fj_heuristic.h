/**
 * @file fj_heuristic.h
 * @brief Feasibility Jump (Luteberget & Sartor, MPC 2023) as a FeasibilityHeuristic
 *
 * See docs/spec-fj-heuristic.md.
 *
 * Registered as "fj" and usable in BOTH roles, with no dispatch code of its own:
 *  - `method=fj`        standalone, over the whole problem;
 *  - `kp.heuristic=fj`  per bucket, driven by the Kernel Pump.
 *
 * A thin adapter over the vendored reference header extern/feasibilityjump/feasibilityjump.hh,
 * which only src/fj_heuristic.cpp includes (it declares global unscoped names). Nothing in this
 * header depends on it: the problem is described here by the adapter's own FjProblem, which is also
 * what the contract tests inspect.
 *
 * PORTABILITY: the problem is read through MIPModelI accessors only, and no solve is ever run, so
 * status() is never called and the adapter behaves the same under solver=cpx and solver=grb. Under
 * Gurobi presolve() reports no reductions, so fj then works on the original model.
 *
 * TWO SEMANTIC GAPS (spec section 3.8):
 *  - getClosestDist() is the unweighted total CONSTRAINT VIOLATION of an INTEGRAL point, not FP's
 *    distance of a fractional point to integrality. KP compares it only within one run, so its
 *    loop is correct, but the value is not comparable across heuristics.
 *  - for the same reason, `real integrality gap` and `projection integrality gap` in an fj run's
 *    .sol file are not meaningful and the results treat them as not applicable.
 *
 * CROSS-INVOCATION STATE (required by the interface contract): only the move total behind
 * getIterations() and the restart seed counter carry over between invocations. Each invocation
 * builds a fresh FJ solver with fresh weights and gets the driver's time limit. There is NO budget
 * shared across invocations, unlike FeasibilityPump's fp.iterLimit.
 */

#ifndef FJ_HEURISTIC_H
#define FJ_HEURISTIC_H

#include <cstdint>
#include <string>
#include <vector>

#include "kernelpump/feasibility_heuristic.h"

namespace dominiqs
{

	/**
	 * The FJ problem as the adapter hands it to the solver: what spec section 3.3 maps a MIPModelI
	 * onto. Kept free of the vendored header's types so the tests can check the mapping directly.
	 */
	struct FjProblem
	{
		struct Row
		{
			char sense; //< 'L', 'G' or 'E' only: range rows have already been split
			double rhs;
			std::vector<int> idx;
			std::vector<double> coef; //< never contains an exact zero
		};

		std::vector<bool> isInteger; //< B and I columns; C otherwise
		std::vector<double> lb, ub;	 //< integer bounds rounded inwards; infinite bounds as +-INFBOUND
		std::vector<double> obj;	 //< objective in MIN sense, after the section 4.2 override chain
		std::vector<Row> rows;

		int numRangeRowsSplit = 0;
		int numZeroCoefsDropped = 0;
		int numInfiniteBounds = 0; //< count of individual infinite lb/ub values

		int ncols() const { return (int)lb.size(); }
	};

	/** Why the last FJ solver run of an invocation stopped. */
	enum class FjStop
	{
		None,		 //< no solver run in this invocation
		Solution,	 //< first feasible point found (fj.improve=0)
		TimeLimit,	 //< the invocation's (or slice's) wall clock ran out
		Stagnation,	 //< effortSinceLastImprovement > fj.maxEffortNoImpr
		EffortLimit, //< fj.maxEffort reached
		Aborted		 //< Ctrl-C
	};

	class FeasibilityJumpHeuristic final : public FeasibilityHeuristic
	{
	public:
		void readConfig() override;
		bool init(MIPModelPtr model, const std::vector<char> &ctype = std::vector<char>()) override;
		HeuristicOutcome run(double timeLimit, const HeuristicStart &start,
							 bool stopOnNoImprovement) override;

		bool foundSolution() const override { return found_solution_; }
		void getSolution(std::vector<double> &x) const override;
		/** The solution's value under the ORIGINAL objective of the caller's model, not the
		 *  section 4.2 override FJ may have searched with. */
		double getPrimalBound() const override { return primal_bound_; }

		/** Lowest unweighted total constraint violation of this invocation's closest point, measured
		 *  on the caller's model; 0 when a solution was found, INFBOUND if FJ never ran. */
		double getClosestDist() const override { return closest_dist_; }
		/** That point, in the caller's space. Integral by construction. */
		void getClosestFrac(std::vector<double> &frac) const override { frac = closest_frac_; }

		/** FJ moves (jumps) summed over all invocations, saturated at INT_MAX. NOT effort, which
		 *  would overflow an int, and not pumping iterations: an fj run's `# iterations` in the
		 *  .sol file means moves. */
		int getIterations() const override;

		std::string name() const override { return "fj"; }

		void validateConfig(bool drivenByKernelPump) const override;

		/* ---------------------------------------------------------------------------------------
		 * Building blocks, static and public so the contract tests can assert each mapping
		 * directly (spec section 6.2) rather than infer it from which point FJ happens to return.
		 * --------------------------------------------------------------------------------------- */

		/**
		 * FJ's objective, in MIN sense: the same if / else-if chain, with the same precedence, as
		 * FeasibilityPump::solveInitialLP and SubMipHeuristic::applyObjectiveOverride
		 * (null > sum-of-binaries > original, then the optional sense flip). See spec section 4.2.
		 */
		static std::vector<double> objectiveCoefficients(const MIPModelI &model, bool forceNull,
														 bool forceSumVars, bool sumVarsMaxSense,
														 bool reverseSense);

		/** Map a model onto FJ's input (spec section 3.3). Throws on a negative range value. */
		static FjProblem buildProblem(const MIPModelI &model, const std::vector<double> &objMin);

		/** No warm start: every variable at the value closest to 0 within its bounds (section 3.5). */
		static std::vector<double> defaultStart(const FjProblem &p);

		/** A warm start projected onto the current bounds: clipped, integers rounded (section 3.5).
		 *  Non-finite entries, and a size mismatch, fall back to defaultStart(). */
		static std::vector<double> projectStart(const FjProblem &p, const std::vector<double> &x);

		/** Unweighted total violation of x on the model's rows (each row's positive violation). */
		static double totalViolation(MIPModelI &model, const std::vector<double> &x);

		/* ---------------------------------------------------------------------------------------
		 * Diagnostics of the last invocation (logging and tests)
		 * --------------------------------------------------------------------------------------- */
		struct CallStats
		{
			int solverRuns = 0;	   //< FJ solver objects run in this invocation
			int restarts = 0;	   //< of which started after a stagnation stop
			int slicesUsed = 0;	   //< time slices entered
			FjStop lastStop = FjStop::None;
			int rowCheckMismatches = 0; //< FJ-feasible points rejected by isSolutionFeasible()
			int64_t moves = 0;			//< moves in this invocation
			std::vector<int> seeds;		//< FJ seed of each solver run, in order
			std::vector<double> firstStart; //< start point of the first run, in FJ's (working) space
			double elapsed = 0.0;
		};
		const CallStats &lastCallStats() const { return stats_; }
		/** The problem built by the last run(), in the working (possibly presolved) space. */
		const FjProblem &lastProblem() const { return problem_; }
		bool hasPresolve() const { return has_presolve_; }

	private:
		/* parameters (spec section 4.1) */
		double max_effort_no_impr_ = 1e8;
		double max_effort_ = 0.0;
		double weight_update_decay_ = 1.0;
		bool restarts_ = true;
		int time_slices_ = 1;
		bool improve_ = false;
		int relax_continuous_ = 0;
		int verbosity_ = 0;
		int64_t callback_effort_ = 500000; //< fj.callbackEffort, undocumented test/tuning knob
		bool mip_presolve_ = true;
		double global_time_limit_ = 1e20;
		uint64_t seed_ = 0;
		bool force_null_obj_ = false;
		bool force_sum_vars_obj_ = false;
		bool force_sum_vars_obj_max_sense_ = false;
		bool reverse_obj_ = false;

		/* models */
		MIPModelPtr original_model_; //< the caller's model: solutions are checked and returned here
		MIPModelPtr model_;			 //< the working model: presolved, or the caller's own object
		bool has_presolve_ = false;
		FjProblem problem_;

		/* cross-invocation state */
		int64_t total_moves_ = 0;
		uint64_t seed_counter_ = 0;

		/* last-invocation results, all in the caller's space */
		bool found_solution_ = false;
		std::vector<double> solution_;
		double primal_bound_ = INFBOUND;
		double closest_dist_ = INFBOUND;
		std::vector<double> closest_frac_;
		CallStats stats_;

		std::vector<double> toCaller(const std::vector<double> &workX) const;
		std::vector<double> toWorking(const std::vector<double> &callerX) const;
		bool acceptSolution(const std::vector<double> &callerX) const;
		double originalObjective(const std::vector<double> &callerX) const;
		int nextSeed();
	};

} // namespace dominiqs

#endif /* FJ_HEURISTIC_H */
