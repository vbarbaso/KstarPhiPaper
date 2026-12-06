
#include <TFile.h>
#include <TH1.h>
#include <TH1D.h>
#include <TGraphErrors.h>
#include <TCanvas.h>
#include <TPad.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TStyle.h>
#include <TString.h>

#include <vector>
#include <string>
#include <cmath>

#include "../include/StyleProposal.h"

void DrawEfficiency(
    const std::string PhiFile =
        "../inputs/Phi_136/inelgr0/PAR.root",
    const std::string KstarFile =
        "../inputs/Kstar0_136/EventSignalLoss.root")
{
    // ============================================================
    // Settings
    // ============================================================

    TH1::AddDirectory(kFALSE);
    gStyle->SetOptStat(0);
    gStyle->SetLineScalePS(2.0);
    gStyle->SetEndErrorSize(3);

    constexpr int nClasses = 11;

    // ============================================================
    // Load files
    // ============================================================

    TFile *filePhi = TFile::Open(PhiFile.c_str(), "READ");
    TFile *fileKstar = TFile::Open(KstarFile.c_str(), "READ");

    if (!filePhi || filePhi->IsZombie() ||
        !fileKstar || fileKstar->IsZombie())
    {
        Printf("ERROR: Cannot open input files.");
        return;
    }

    // ============================================================
    // Load histograms
    // ============================================================

    std::vector<TH1 *> hPhi(nClasses);
    std::vector<TH1 *> hKstar(nClasses);

    hPhi[0] = dynamic_cast<TH1 *>(
        filePhi->Get("Correction/Efficiency/hEffAcc_MB"));

    for (int i = 1; i < nClasses; ++i)
        hPhi[i] = dynamic_cast<TH1 *>(
            filePhi->Get(Form("Correction/Efficiency/hEffAcc_%02d", i - 1)));

    for (int i = 0; i < nClasses; ++i)
        hKstar[i] = dynamic_cast<TH1 *>(
            fileKstar->Get(Form("heff_%d", i)));

    for (int i = 0; i < nClasses; ++i)
    {
        if (!hPhi[i] || !hKstar[i])
        {
            Printf("ERROR: Missing efficiency histogram, class %d.", i);
            return;
        }
    }

    // ============================================================
    // Convert TH1 to TGraphErrors
    // ============================================================

    auto ToGraph = [](TH1 *h, const char *name)
    {
        auto *g = new TGraphErrors();
        g->SetName(name);

        int point = 0;

        for (int b = 1; b <= h->GetNbinsX(); ++b)
        {
            const double x = h->GetBinCenter(b);
            const double y = h->GetBinContent(b);

            if (!std::isfinite(x) || !std::isfinite(y) || y <= 0.)
                continue;

            g->SetPoint(point, x, y);
            g->SetPointError(
                point,
                0.5 * h->GetBinWidth(b),
                h->GetBinError(b));

            ++point;
        }

        return g;
    };

    std::vector<TGraphErrors *> gPhi(nClasses);
    std::vector<TGraphErrors *> gKstar(nClasses);

    for (int i = 0; i < nClasses; ++i)
    {
        gPhi[i] = ToGraph(hPhi[i], Form("gPhi_%d", i));
        gKstar[i] = ToGraph(hKstar[i], Form("gKstar_%d", i));
    }

    // ============================================================
    // Common drawing function
    // ============================================================

    auto DrawPanel = [&](const std::vector<TGraphErrors *> &graphs,
                         TPad *pad, double xmin, double xmax,
                         bool leftPanel, int markerStyle,
                         const char *particle, const char *suffix)
    {
        pad->cd();

        auto *frame = new TH1D(
            Form("frame_%s", suffix), "", 100, xmin, xmax);

        SetHistStyle(frame, kWhite, 0., 20, 0.7, 1, 1);

        frame->GetXaxis()->SetTitle("#it{p}_{T} (GeV/#it{c})");
        frame->GetYaxis()->SetTitle("#varepsilon_{acc#timeseff}");
        frame->GetYaxis()->SetRangeUser(0., 1.);

        if (!leftPanel)
        {
            frame->GetYaxis()->SetTitle("");
            frame->GetYaxis()->SetLabelSize(0.);
        }

        frame->Draw();

        for (int i = 0; i < nClasses; ++i)
        {
            const int color = (i == 0) ? kBlack : kColorsMult[i - 1];

            graphs[i]->SetLineColor(color);
            graphs[i]->SetLineWidth(2);
            graphs[i]->SetMarkerColor(color);
            graphs[i]->SetMarkerStyle(markerStyle);
            graphs[i]->SetMarkerSize(0.8);

            graphs[i]->Draw("P E1 SAME");
        }

        TLatex latex;
        latex.SetNDC();
        latex.SetTextFont(42);

        if (leftPanel)
        {
            latex.SetTextSize(0.065);
            latex.DrawLatex(0.22, 0.86, "#bf{ALICE}");

            latex.SetTextSize(0.045);
            latex.DrawLatex(0.22, 0.79,
                            "pp, #sqrt{#it{s}} = 13.6 TeV");
            latex.DrawLatex(0.22, 0.72, "|#it{y}| < 0.5");
        }

        latex.SetTextSize(0.055);
        latex.DrawLatex(leftPanel ? 0.74 : 0.62, 0.86, particle);
    };

    // ============================================================
    // Common legend function
    // ============================================================

    auto DrawLegend = [&](double x1, double y1, double x2, double y2,
                          const std::vector<TGraphErrors *> &graphs)
    {
        auto *leg = new TLegend(x1, y1, x2, y2);

        SetLegend(leg);
        leg->SetNColumns(4);
        leg->SetTextSize(0.030);

        leg->AddEntry(graphs[0], "0-100%", "p");

        for (int i = 1; i < nClasses; ++i)
            leg->AddEntry(graphs[i], multiplicityClasses[i - 1].c_str(), "p");

        leg->Draw();
    };

    // ============================================================
    // Individual canvases
    // ============================================================

    auto *cKstar = new TCanvas(
        "cKstarEfficiency", "Kstar Efficiency", 700, 700);

    SetPad(cKstar);

    DrawPanel(gKstar, cKstar, 0., 21., true, 20,
              "K*^{0}(892)", "Kstar");

    DrawLegend(0.25, 0.20, 0.95, 0.35, gKstar);

    cKstar->SaveAs("../figures/Efficiency_Kstar.pdf");

    auto *cPhi = new TCanvas(
        "cPhiEfficiency", "Phi Efficiency", 700, 700);

    SetPad(cPhi);

    DrawPanel(gPhi, cPhi, 0.4, 15., true, 20,
              "#phi(1020)", "Phi");

    DrawLegend(0.25, 0.20, 0.95, 0.35, gPhi);

    cPhi->SaveAs("../figures/Efficiency_Phi.pdf");

    // ============================================================
    // Combined canvas: Kstar (left), Phi (right)
    // ============================================================

    auto *cCombined = new TCanvas(
        "cCombinedEfficiency", "Combined Efficiency", 1300, 700);

    auto *padK = new TPad("padK", "", 0., 0., 0.5, 1.);
    auto *padP = new TPad("padP", "", 0.5, 0., 1., 1.);

    padK->SetLeftMargin(0.16);
    padK->SetRightMargin(0.);
    padK->SetTopMargin(0.04);
    padK->SetBottomMargin(0.15);
    padK->SetTickx();
    padK->SetTicky();

    padP->SetLeftMargin(0.);
    padP->SetRightMargin(0.16);
    padP->SetTopMargin(0.04);
    padP->SetBottomMargin(0.15);
    padP->SetTickx();
    padP->SetTicky();

    padK->Draw();
    padP->Draw();

    DrawPanel(gKstar, padK, 0., 21., true, 20,
              "K*^{0}(892)", "KstarCombined");

    DrawPanel(gPhi, padP, 0.4, 15., false, 20,
              "#phi(1020)", "PhiCombined");

    DrawLegend(0.07, 0.18, 0.83, 0.3, gPhi);

    cCombined->SaveAs("../figures/Efficiency_Combined.pdf");

    // ============================================================
    // Done
    // ============================================================

    Printf("Efficiency plots successfully created.");

    filePhi->Close();
    fileKstar->Close();
}
