#include <openbabel/babelconfig.h>
#include <openbabel/mol.h>
#include <openbabel/obconversion.h>
#include <openbabel/builder.h>
#include <openbabel/forcefield.h>

#include <cstdlib>

#if defined(_WIN32)
// The fuzz targets also build in the regular CTest tree (with the
// standalone replay main), including on Windows, where the POSIX APIs
// below do not exist.
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#else
#include <unistd.h>
#include <sys/stat.h>
#endif

#include <vector>
#include <string>

// Vendored alongside this file (LLVM Apache-2.0 WITH LLVM-exception)
// so the harness compiles outside of an LLVM/libfuzzer toolchain — in
// particular under GCC, where the libfuzzer headers aren't shipped.
#include "FuzzedDataProvider.h"

using namespace OpenBabel;

// Make the OpenBabel data directory (atom types, force-field parameter
// files) available: the OSS-Fuzz fuzz build does not `make install`, so
// without it every OBForceField::Setup() below fails on parameter loading
// and the whole force-field machinery stays dark in coverage. The
// integration build.sh stages the data files as $OUT/openbabel-data, next
// to the fuzz binaries. An externally set BABEL_DATADIR always wins
// (the CTest harness sets exactly that).

// Path of the running executable, or "" when it cannot be determined.
static std::string GetExecutablePath() {
#if defined(_WIN32)
    char buf[4096];
    const DWORD n = GetModuleFileNameA(nullptr, buf, static_cast<DWORD>(sizeof(buf)));
    if (n == 0 || n >= sizeof(buf)) return "";
    return std::string(buf, n);
#else
    char buf[4096];
    const ssize_t n = readlink("/proc/self/exe", buf, sizeof(buf) - 1);
    if (n <= 0) return "";
    buf[n] = '\0';
    return std::string(buf, static_cast<size_t>(n));
#endif
}

static bool DirExists(const std::string& path) {
#if defined(_WIN32)
    const DWORD attrs = GetFileAttributesA(path.c_str());
    return attrs != INVALID_FILE_ATTRIBUTES &&
           (attrs & FILE_ATTRIBUTE_DIRECTORY) != 0;
#else
    struct stat st;
    return ::stat(path.c_str(), &st) == 0 && S_ISDIR(st.st_mode);
#endif
}

static void SetEnvValue(const char* name, const char* value) {
#if defined(_WIN32)
    _putenv_s(name, value);
#else
    setenv(name, value, 0);
#endif
}

static void SetupDataDir() {
    static bool done = false;
    if (done) return;
    done = true;
    if (getenv("BABEL_DATADIR") != nullptr) return;

    // Candidate locations of the staged data directory, most specific
    // first: the sibling of the running executable, then the current
    // working directory (the fallback for when the executable path cannot
    // be determined — e.g. no /proc/self/exe — and also where the OSS-Fuzz
    // runner starts, with the data staged next to the binaries).
    std::vector<std::string> candidates;
    const std::string exe = GetExecutablePath();
    if (!exe.empty()) {
        const size_t slash = exe.find_last_of("/\\");
        if (slash != std::string::npos) {
            candidates.push_back(exe.substr(0, slash) + "/openbabel-data");
        }
    }
    candidates.push_back("openbabel-data");

    for (const std::string& candidate : candidates) {
        if (!DirExists(candidate)) continue;
        // Only point BABEL_DATADIR at a directory that actually exists:
        // OpenDatafile() prefers BABEL_DATADIR over the compiled-in data
        // directory and never falls back once the variable is set, so a
        // bogus value would break data-file loading rather than help.
        SetEnvValue("BABEL_DATADIR", candidate.c_str());
        return;
    }

    // Nothing staged anywhere: leave BABEL_DATADIR unset so Open Babel
    // uses its compiled-in data directory (installed builds), and report
    // the gap once — StopLogging() below would otherwise hide that
    // force-field parameter loading may fail.
    obErrorLog.ThrowError(
        "SetupDataDir",
        "No openbabel-data directory found next to the executable or in "
        "the current working directory; force-field parameter loading may "
        "fail. Set BABEL_DATADIR to point at the OpenBabel data files.",
        obWarning);
}

extern "C" int LLVMFuzzerTestOneInput(const uint8_t *Data, size_t Size) {
    SetupDataDir();
    if (Size < 2) return 0;
    
    FuzzedDataProvider fdp(Data, Size);
    
    // List of common input formats in OpenBabel
    static const std::vector<std::string> formats = {
        "smi", "smiles", "sdf", "mol", "pdb", "ent", "xyz", "cml", "inchi", "mna", "can"
    };
    
    int format_idx = fdp.ConsumeIntegralInRange<int>(0, formats.size() - 1);
    std::string format = formats[format_idx];
    std::string input = fdp.ConsumeRandomLengthString();
    
    if (input.empty()) return 0;

    obErrorLog.StopLogging();

    OBMol mol;
    OBConversion conv;
    if (conv.SetInFormat(format.c_str())) {
        if (conv.ReadString(&mol, input)) {
            // Randomly perform various operations
            
            if (fdp.ConsumeBool()) {
                // Perception routines
                mol.FindSSSR();
                mol.FindLSSR();
                mol.FindRingAtomsAndBonds();
                mol.PerceiveBondOrders();
                mol.FindAngles();
                mol.FindTorsions();
                mol.GetFormula();
                mol.GetMolWt();
                mol.GetExactMass();
            }
            
            if (fdp.ConsumeBool()) {
                // Hydrogens
                if (fdp.ConsumeBool()) {
                    mol.AddHydrogens();
                } else {
                    mol.DeleteHydrogens();
                }
            }

            if (fdp.ConsumeBool()) {
                // 3D Builder
                OBBuilder builder;
                builder.Build(mol);
            }
            
            if (fdp.ConsumeBool()) {
                // Force Fields
                static const std::vector<std::string> ff_names = {
                    "MMFF94", "UFF", "GAFF", "Ghemical"
                };
                int ff_idx = fdp.ConsumeIntegralInRange<int>(0, ff_names.size() - 1);
                std::string ff_name = ff_names[ff_idx];
                OBForceField *ff = OBForceField::FindType(ff_name.c_str());
                if (ff && ff->Setup(mol)) {
                    ff->Energy();
                    uint8_t min_steps = fdp.ConsumeIntegralInRange<uint8_t>(0, 10);
                    if (min_steps > 0) {
                        ff->SteepestDescent(min_steps);
                        ff->ConjugateGradients(min_steps);
                    }
                }
            }
        }
    }

    return 0;
}
