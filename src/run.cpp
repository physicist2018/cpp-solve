// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Шмирко Константин Александрович <kshmirko@dvo.ru>
#include "run.hpp"

#include <cctype>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "args.hpp"
#include "batch.hpp"
#include "console.hpp"
#include "json.hpp"
#include "report_doc.hpp"
#include "service.hpp"

#ifndef CSOLVE_VERSION
#define CSOLVE_VERSION "1.0.0"
#endif

namespace csolve {

namespace {

std::string lowercase(std::string s) {
  for (char& ch : s)
    ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
  return s;
}

void run(const Args& a, Console& c, double tAll) {
  if (!a.batch.empty()) {
    runBatch(a, c);
    c.phase("total", tAll);
    return;
  }

  RunRequest req;
  req.args = a;
  req.demo = a.data.empty();
  if (!req.demo) req.input = loadJsonInput(a.data);

  const RunResult r = computeRun(req, c);

  if (!a.json.empty()) exportJson(r, a, c);
  const std::vector<ReportFigure> figures = exportPlots(r, a, c);
  c.phase("total", tAll);
  if (!a.report.empty())
    exportReport(r, a, c, figures, c.capturedOut(), c.capturedWarnings());
}

}  // namespace

int runMain(const std::vector<std::string>& argv) {
  try {
    Args a = parseArgs(argv);
    if (a.version) {
      std::cout << "csolve " << CSOLVE_VERSION << "\n";
      return 0;
    }
    if (a.help) {
      std::cout << usageText();
      return 0;
    }
    const bool timing = std::getenv("CSOLVE_TIME") != nullptr;
    std::ostringstream capOut, capErr;
    const bool capture = !a.report.empty();
    Console c(std::cout, std::cerr, timing, capture ? &capOut : nullptr,
              capture ? &capErr : nullptr);
#ifndef CSOLVE_PLOT_INTERNAL
    if (a.plotting == "internal") {
      c.warnf(
          "[warning] --plotting=internal is not available in this build; "
          "using gnuplot\n");
      a.plotting = "gnuplot";
    }
#else
    if (a.plotting == "internal" && a.plotFormat != "svg") {
      c.warnf(
          "[warning] --plotting=internal renders SVG; plot format switched "
          "from %s to svg\n",
          a.plotFormat.c_str());
      a.plotFormat = "svg";
      if (!a.out.empty()) {
        std::filesystem::path outPath(a.out);
        if (lowercase(outPath.extension().string()) != ".svg") {
          outPath.replace_extension(".svg");
          c.warnf("[warning] --plotting=internal: plot output renamed to %s\n",
                  outPath.string().c_str());
          a.out = outPath.string();
        }
      }
    }
#endif
    if (!a.report.empty() && !a.noPlot) {
      if (a.plotFormat != "svg") {
        c.warnf("[warning] --report: plot format switched from %s to svg\n",
                a.plotFormat.c_str());
        a.plotFormat = "svg";
      }
      if (!a.out.empty()) {
        std::filesystem::path outPath(a.out);
        if (lowercase(outPath.extension().string()) != ".svg") {
          outPath.replace_extension(".svg");
          c.warnf("[warning] --report: plot output renamed to %s\n",
                  outPath.string().c_str());
          a.out = outPath.string();
        }
      }
    }
    const double tAll = nowSec();
    run(a, c, tAll);
    return 0;
  } catch (const std::exception& e) {
    std::cerr << "error: " << e.what() << "\n";
    return 1;
  }
}

}  // namespace csolve
