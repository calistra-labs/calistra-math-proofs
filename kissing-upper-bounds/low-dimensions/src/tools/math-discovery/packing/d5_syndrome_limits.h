/* Products on the unit sphere. See D5SyndromeFrames.md and D5PairCounts.md.
   Point floors are internal counts for sizes 37 through 40. */
#ifndef CNC_D5_SYNDROME_LIMITS_H
#define CNC_D5_SYNDROME_LIMITS_H
enum { QS_GRID=8192, QS_POINTS=59, QS_LINES=14 };
static const int qs_prefix_cap[4]={0,2,6,12};
static const int qs_point_floor[4]={36,48,56,64};
/* Columns Y+Z, Y, 2Y+Z from the signed walk in d5_gram_triples.inc. */
static const int qs_charges[5][3]={{8,5,15},{12,7,22},{16,8,29},{20,9,33},{24,7,35}};
static const int qs_cycle_floor[5]={70,71,72,71,68};
#endif
