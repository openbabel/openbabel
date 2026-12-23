// Format-parser matrix harness: feeds the fuzz payload as a whole file to
// the reader of one OpenBabel format, chosen per input.
//
// Coverage triage (2026-12-22) showed a large set of file-format readers
// with almost no live coverage (cif/mmcif/pdbqt/MCDL/Gaussian/GAMESS/ADF/
// NWChem/MOPAC/FCHK/Tinker/PQR/VASP/GULP/DMol3/thermo/...): the existing
// fuzz_convert target picks one of >150 registered formats uniformly at
// random per execution, so mutation never digs deep into any single text
// format, and no other harness addresses them at all. This target pins the
// format per input (trailing selector byte, content in front), which lets
// libFuzzer accumulate format-specific structure in the corpus and drive
// each reader deep, the way fuzz_obconversion_sdf already does for SDF.
//
// The list is curated to the dark readers; IDs that are only registered
// once the fuzz build enables libxml2/rapidjson/inchi (CML/XML family,
// JSON family, InChI) fail SetInFormat harmlessly when absent.
//
// When LIB_FUZZING_ENGINE is unset, standalone_main.cc supplies main()
// and this also runs as a plain CTest regression case.
#include <openbabel/babelconfig.h>
#include <openbabel/mol.h>
#include <openbabel/obconversion.h>

#include <string>
#include <vector>

// Vendored alongside this file (LLVM Apache-2.0 WITH LLVM-exception)
// so the harness compiles outside of an LLVM/libfuzzer toolchain — in
// particular under GCC, where the libfuzzer headers aren't shipped.
#include "FuzzedDataProvider.h"

using namespace OpenBabel;

static const std::vector<std::string> &darkFormats() {
    static const std::vector<std::string> formats = {
        // plain-text structure/compchem readers with dark coverage.
        // Five further dark readers are intentionally NOT listed because
        // fuzzing them immediately surfaced real, user-reachable memory
        // leaks (quarantined reproducers in the run report): the InChI
        // reader (bundled libinchi), GAMESS output (gamessformat.cpp:252),
        // Gaussian output (gaussformat.cpp:569), ChemDraw binary CDX (via
        // OBMol::NewAtom), and MCDL/FCHK (shared OBLocale::SetLocale leak
        // on early-return paths, locale.cpp:103). Those surfaces are
        // deferred until upstream fixes the leaks. The CML/XML family
        // (libxml2-gated) stays out as well: the OSS-Fuzz runner image has
        // no libxml2 runtime and a static libxml2 closure cannot be linked
        // ABI-compatibly (see the run report).
        "cif", "mmcif", "pdbqt", "adfout", "nwo",
        "ck", "mopout", "txyz", "pqr", "VASP", "got", "outmol",
        "therm", "orca", "siesta", "pos", "dallog", "c09out", "cof",
        "POSFF", "lpmd", "gukout", "wln", "fs",
        // registered once the fuzz build enables rapidjson (integration
        // build-configuration change riding with this harness); harmless
        // no-ops when a format is not registered
        "cdjson", "cjson", "pcjson", "ket",
    };
    return formats;
}

extern "C" int LLVMFuzzerTestOneInput(const uint8_t *Data, size_t Size) {
    if (Size < 2) return 0;

    obErrorLog.StopLogging();

    FuzzedDataProvider fdp(Data, Size);
    // FuzzedDataProvider consumes integrals from the back: the trailing
    // byte(s) select the format, the remaining bytes are the file content.
    const size_t idx = fdp.ConsumeIntegralInRange<size_t>(0, darkFormats().size() - 1);
    const std::string input = fdp.ConsumeRemainingBytesAsString();
    if (input.empty()) return 0;

    OBConversion conv;
    if (!conv.SetInFormat(darkFormats()[idx].c_str())) return 0;

    OBMol mol;
    try {
        conv.ReadString(&mol, input);
    } catch (...) {
        // readers should not throw; swallow and keep hunting memory bugs
    }

    return 0;
}
