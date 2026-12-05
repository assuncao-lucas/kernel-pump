/**
 * @file rowbounds.h
 * @brief Conversions between CPLEX-style rows (sense, rhs, range) and [lower, upper] row bounds.
 *
 * MIPModelI follows CPLEX's row encoding, while CBC (MIPster) and HiGHS store every row as
 * lower <= a'x <= upper. Both backends convert at their class boundary with these helpers, so the
 * two directions stay consistent. Infinite bounds are +-INFBOUND (1e20) on both sides: each backend
 * translates its own infinity before calling them.
 */

#ifndef KERNELPUMP_ROWBOUNDS_H
#define KERNELPUMP_ROWBOUNDS_H

#include <utils/floats.h> // INFBOUND

namespace kp
{
	/* Row in CPLEX terms from [lo, up]: a ranged row is reported as rhs = lo, range = up - lo >= 0,
	 * i.e. [rhs, rhs + range], which is how rhs()/range() report it (row() then moves rhs to the
	 * upper end, see normalizeRangedRow in mipmodel.h). A free row is sense 'N'. */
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

	/* [lo, up] from a row in CPLEX terms, as addRow() receives it: a ranged row allows
	 * [rhs, rhs + rngval] when rngval >= 0 and [rhs + rngval, rhs] otherwise (CPXaddrows semantics).
	 * Returns false for a sense it does not know. */
	inline bool boundsFromRow(char sense, double rhs, double rngval, double &lo, double &up)
	{
		switch (sense)
		{
		case 'L':
			lo = -INFBOUND;
			up = rhs;
			return true;
		case 'G':
			lo = rhs;
			up = INFBOUND;
			return true;
		case 'E':
			lo = rhs;
			up = rhs;
			return true;
		case 'R':
			lo = (rngval >= 0.0) ? rhs : rhs + rngval;
			up = (rngval >= 0.0) ? rhs + rngval : rhs;
			return true;
		case 'N':
			lo = -INFBOUND;
			up = INFBOUND;
			return true;
		default:
			return false;
		}
	}
} // namespace kp

#endif /* KERNELPUMP_ROWBOUNDS_H */
