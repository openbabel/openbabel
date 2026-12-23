// Conformer / rotor search harness: parses a small molecule, generates 3D
// coordinates and then drives the conformer machinery — OBConformerSearch
// (genetic algorithm over rotors), OBRotorList / OBRotor key permutation
// through OBForceField::FastRotorSearch, and force-field optimisation.
//
// Coverage triage (2026-12-22): src/rotor.cpp (756 lines), src/rotamer.cpp
// (455) had ZERO coverage by any fuzz target, and conformersearch.cpp /
// confsearch.cpp were not even compiled (Eigen3 missing in the fuzz build).
// No existing harness performs any conformer work, so this machinery was
// unreachable. The OSS-Fuzz integration riding with this harness enables
// Eigen3 and stages the OpenBabel data directory so force-field Setup()
// succeeds (parameter files are needed by every search below).
//
// Inputs are bounded (<= 80 atoms, <= 10 rotors, small GA budgets) so no
// input can turn the genetic algorithm or permutational rotor search into
// a timeout; everything beyond the guard is skipped, not slowed down.
//
// When LIB_FUZZING_ENGINE is unset, standalone_main.cc supplies main()
// and this also runs as a plain CTest regression case.
#include <openbabel/babelconfig.h>
#include <openbabel/mol.h>
#include <openbabel/obconversion.h>
#include <openbabel/builder.h>
#include <openbabel/forcefield.h>
#include <openbabel/rotor.h>
#include <openbabel/conformersearch.h>

#include <cstdlib>
#include <unistd.h>

#include <string>
#include <vector>

// Vendored alongside this file (LLVM Apache-2.0 WITH LLVM-exception)
// so the harness compiles outside of an LLVM/libfuzzer toolchain — in
// particular under GCC, where the libfuzzer headers aren't shipped.
#include "FuzzedDataProvider.h"

using namespace OpenBabel;

// See fuzz_molecule.cpp: OSS-Fuzz does not `make install`, so point
// BABEL_DATADIR at the data directory staged next to the binaries.
static void SetupDataDir() {
    static bool done = false;
    if (done) return;
    done = true;
    if (getenv("BABEL_DATADIR") != nullptr) return;

    char buf[4096];
    ssize_t n = readlink("/proc/self/exe", buf, sizeof(buf) - 1);
    if (n <= 0) return;
    buf[n] = '\0';
    std::string exe(buf);
    const size_t slash = exe.find_last_of('/');
    const std::string dir = (slash == std::string::npos) ? "." : exe.substr(0, slash);
    setenv("BABEL_DATADIR", (dir + "/openbabel-data").c_str(), 0);
}

static const char *kForceFields[] = {"MMFF94", "UFF", "GAFF", "Ghemical"};
static const char *kFormats[] = {"smi", "mol", "sdf"};

extern "C" int LLVMFuzzerTestOneInput(const uint8_t *Data, size_t Size) {
    SetupDataDir();
    if (Size < 3) return 0;

    obErrorLog.StopLogging();

    FuzzedDataProvider fdp(Data, Size);
    const int fmt_idx = fdp.ConsumeIntegralInRange<int>(0, 2);
    const std::string input = fdp.ConsumeRandomLengthString();
    if (input.empty()) return 0;

    const int ff_idx = fdp.ConsumeIntegralInRange<int>(0, 3);
    const bool permute = fdp.ConsumeBool();
    const int steps = fdp.ConsumeIntegralInRange<int>(0, 8);

    OBMol mol;
    OBConversion conv;
    if (!conv.SetInFormat(kFormats[fmt_idx])) return 0;
    if (!conv.ReadString(&mol, input)) return 0;

    if (mol.NumAtoms() < 2 || mol.NumAtoms() > 80) return 0;

    // generate initial 3D coordinates, then run the conformer machinery
    OBBuilder builder;
    builder.Build(mol);

    OBForceField *ff = OBForceField::FindType(kForceFields[ff_idx]);
    if (!ff) return 0;
    if (!ff->Setup(mol)) return 0;

    // permutational rotor search (rotor.cpp / rotamer.cpp), bounded
    OBRotorList rl;
    if (rl.Setup(mol) && rl.Size() > 0 && rl.Size() <= 10) {
        ff->FastRotorSearch(permute);
    }

    // genetic-algorithm conformer search (conformersearch.cpp /
    // confsearch.cpp), small budgets only
    OBConformerSearch cs;
    if (cs.Setup(mol, 5, 2, 5, 5)) {
        cs.Search();
        cs.GetConformers(mol);
    }

    if (steps > 0) {
        ff->SteepestDescent(steps);
        ff->ConjugateGradients(steps);
    }

    return 0;
}
