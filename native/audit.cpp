// Diagnostic replay ONLY, linked with GNU ld --wrap. The primary binary
// does not link this file. Pass through the original arguments, then log
// the completed summary before the upstream caller discards it.
#include <ceres/ceres.h>
#include <iomanip>
#include <iostream>

using Solve = void(const ceres::Solver::Options&, ceres::Problem*, ceres::Solver::Summary*);
extern "C" Solve real_solve asm("__real__ZN5ceres5SolveERKNS_6Solver7OptionsEPNS_7ProblemEPNS0_7SummaryE");
extern "C" Solve logged_solve asm("__wrap__ZN5ceres5SolveERKNS_6Solver7OptionsEPNS_7ProblemEPNS0_7SummaryE");

void logged_solve(const ceres::Solver::Options& opts, ceres::Problem* problem,
                  ceres::Solver::Summary* summary)
{
    real_solve(opts, problem, summary);
    const auto& s = *summary;
    std::cerr << "CERES," << opts.max_num_iterations << ','
              << ceres::LinearSolverTypeToString(s.linear_solver_type_used) << ','
              << ceres::SparseLinearAlgebraLibraryTypeToString(s.sparse_linear_algebra_library_type)
              << ',' << s.num_effective_parameters_reduced << ','
              << ceres::TerminationTypeToString(s.termination_type) << ','
              << s.IsSolutionUsable() << ','
              << (s.iterations.empty() ? -1 : s.iterations.back().iteration) << ','
              << std::setprecision(17) << s.initial_cost << ',' << s.final_cost << '\n';
}
