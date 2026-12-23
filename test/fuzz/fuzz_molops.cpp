// Component-API harness for molecular analysis operations that no fuzz
// target exercised (2026-12-22 triage): OBDescriptor plugins (descriptor.cpp
// 370 dark), OBChargeModel plugins incl. the Eigen-gated eem/eqeq/qeq/qtpie
// models, OBIsomorphismMapper (isomorphism.cpp 439 dark), tautomer
// enumeration (tautomer.cpp, newly compiled) and OBSpectrophore
// (spectrophore.cpp, newly compiled). PDB inputs additionally drive the
// deep chain/residue perception (OBChainsParser, chains.cpp 1168 dark)
// during parsing itself.
//
// Families are selected by an option byte so each execution stays cheap;
// atom counts are bounded before the analysis ops.
//
// The OSS-Fuzz integration riding with this harness enables Eigen3 and
// stages the OpenBabel data directory (needed by the eem/eqeq/qeq/qtpie
// charge models and the descriptor data tables).
//
// When LIB_FUZZING_ENGINE is unset, standalone_main.cc supplies main()
// and this also runs as a plain CTest regression case.
#include <openbabel/babelconfig.h>
#include <openbabel/mol.h>
#include <openbabel/obconversion.h>
#include <openbabel/descriptor.h>
#include <openbabel/chargemodel.h>
#include <openbabel/isomorphism.h>
#include <openbabel/query.h>
#include <openbabel/tautomer.h>
#include <openbabel/spectrophore.h>

#include <cstdlib>
#include <unistd.h>

#include <string>
#include <vector>

// Vendored alongside this file (LLVM Apache-2.0 WITH LLVM-exception)
// so the harness compiles outside of an LLVM/libfuzzer toolchain — in
// particular under GCC, where the libfuzzer headers aren't shipped.
#include "FuzzedDataProvider.h"

using namespace OpenBabel;

// See fuzz_molecule.cpp: point BABEL_DATADIR at the staged data directory.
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

static const char *kFormats[] = {"smi", "pdb", "sdf", "mol"};

// counts discovered tautomers; enumeration itself is upstream-bounded
class CountingTautomerFunctor : public TautomerFunctor {
  public:
    void operator()(OBMol *mol) override { ++count; }
    unsigned int count = 0;
};

extern "C" int LLVMFuzzerTestOneInput(const uint8_t *Data, size_t Size) {
    SetupDataDir();
    if (Size < 3) return 0;

    obErrorLog.StopLogging();

    FuzzedDataProvider fdp(Data, Size);
    const int fmt_idx = fdp.ConsumeIntegralInRange<int>(0, 3);
    const std::string input = fdp.ConsumeRandomLengthString();
    if (input.empty()) return 0;
    const uint8_t ops = fdp.ConsumeIntegral<uint8_t>();

    OBMol mol;
    OBConversion conv;
    if (!conv.SetInFormat(kFormats[fmt_idx])) return 0;
    if (!conv.ReadString(&mol, input)) return 0;

    if (mol.NumAtoms() < 1 || mol.NumAtoms() > 120) return 0;

    if (ops & 0x01) {
        // sweep every registered descriptor (MW, TPSA, logP, HBA, ...)
        std::vector<std::string> ids;
        OBPlugin::ListAsVector("descriptors", "ids", ids);
        for (const auto &id : ids) {
            OBDescriptor *d = OBDescriptor::FindType(id.c_str());
            if (d) (void)d->Predict(&mol);
        }
    }

    if (ops & 0x02) {
        // sweep every registered charge model (gasteiger, mmff94, eem,
        // eqeq, qeq, qtpie — the Eigen-gated ones need the data dir)
        std::vector<std::string> ids;
        OBPlugin::ListAsVector("charges", "ids", ids);
        for (const auto &id : ids) {
            OBChargeModel *cm = OBChargeModel::FindType(id.c_str());
            if (cm) (void)cm->ComputeCharges(mol);
        }
    }

    if (ops & 0x04 && mol.NumAtoms() <= 60) {
        // automorphism / isomorphism mapping of the molecule onto itself
        OBConversion out;
        if (out.SetOutFormat("smi")) {
            std::string smi = out.WriteString(&mol, false);
            if (!smi.empty()) {
                OBQuery *query = CompileSmilesQuery(smi);
                if (query) {
                    OBIsomorphismMapper *mapper =
                        OBIsomorphismMapper::GetInstance(query);
                    if (mapper) {
                        OBIsomorphismMapper::Mappings maps;
                        mapper->MapUnique(&mol, maps);
                        delete mapper;
                    }
                    delete query;
                }
            }
        }
    }

    if (ops & 0x08 && mol.NumAtoms() <= 80) {
        CountingTautomerFunctor functor;
        EnumerateTautomers(&mol, functor);
    }

    if (ops & 0x10) {
        OBSpectrophore sp;
        (void)sp.GetSpectrophore(&mol);
    }

    return 0;
}
