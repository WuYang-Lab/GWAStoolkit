#ifndef GWASTOOLKIT_WORKFLOW_HPP
#define GWASTOOLKIT_WORKFLOW_HPP

#include "GWAStoolkit.hpp"

// Run the complete flag-driven GWAS workflow in memory.  The input is read
// once, Initial QC is applied once, enabled operations are executed in their
// fixed order, and Final QC/deduplication are applied before the single write.
void run_unified_workflow(const Args_GWAStoolkit& args);

#endif
