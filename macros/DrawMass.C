
#include <iostream>
#include <vector>
#include <string>
#include <cmath>

#include <TFile.h>
#include <THnSparse.h>
#include <TH1D.h>
#include <TCanvas.h>
#include <TGraphErrors.h>
#include <TLegend.h>
#include <TLine.h>
#include <TLatex.h>
#include <TStyle.h>
#include <TAxis.h>
#include "../include/StyleProposal.h"

// ================================================================
// DrawMass.C
// Mass of phi(1020) vs pT for INEL and multiplicity classes
// ================================================================

void DrawMass()
{
    // ------------------------------------------------------------
    // INPUTS
    // ------------------------------------------------------------

    const std::string multFile = "../inputs/Phi_136/inelgr0/PAR.root";
    const std::string mbFile = "../inputs/Phi_136/inel/PAR.root";

    const char *multSparseName = "sResults";
    const char *mbSparseName = "sResultsMB";

    // ------------------------------------------------------------
    // CONFIGURATION
    // ------------------------------------------------------------

    constexpr double pdgMass = 1.019461;

    // Axis 0: fitted parameter
    const char *parameterName = "Mean";

    // Axis 1: pT
    constexpr int ptAxis = 1;

    // Axis 2: multiplicity
    constexpr int multAxis = 2;

    // Mass range
    constexpr double massMin = 1.017;
    constexpr double massMax = 1.022;

    // ------------------------------------------------------------
    // STYLE
    // ------------------------------------------------------------

    gStyle->SetOptStat(0);
    gStyle->SetLineScalePS(3);

    // ------------------------------------------------------------
    // OPEN FILES
    // ------------------------------------------------------------

    TFile *fMult = TFile::Open(multFile.c_str(), "READ");
    TFile *fMB = TFile::Open(mbFile.c_str(), "READ");

    if (!fMult || fMult->IsZombie() || !fMB || fMB->IsZombie())
    {
        std::cerr << "ERROR: Cannot open input files!" << std::endl;
        return;
    }

    THnSparse *sMult = dynamic_cast<THnSparse *>(fMult->Get(multSparseName));
    THnSparse *sMB = dynamic_cast<THnSparse *>(fMB->Get(mbSparseName));
    if (!sMult || !sMB)
    {
        std::cerr << "ERROR: Cannot find input sparse histograms!" << std::endl;
        return;
    }

    // ------------------------------------------------------------
    // FIND THE MEAN PARAMETER BIN
    // ------------------------------------------------------------

    TAxis *parameterAxis = sMult->GetAxis(0);
    int meanBin = -1;

    for (int b = 1; b <= parameterAxis->GetNbins(); ++b)
    {
        std::string label = parameterAxis->GetBinLabel(b);
        if (label == parameterName)
        {
            meanBin = b;
            break;
        }
    }

    if (meanBin < 0)
    {
        std::cerr << "ERROR: Cannot find parameter "
                  << parameterName << std::endl;
        return;
    }

    std::cout << "Mean parameter found in bin " << meanBin << std::endl;

    // ------------------------------------------------------------
    // PRINT AXIS INFORMATION
    // ------------------------------------------------------------

    std::cout << "\nMultiplicity axis:" << std::endl;
    TAxis *ceAxis = sMult->GetAxis(multAxis);

    // ------------------------------------------------------------
    // FUNCTION: PROJECT MASS VS PT
    //
    // ceBin = 0: integrate over all multiplicity bins
    // ceBin > 0: select a specific multiplicity bin
    // ------------------------------------------------------------

    auto ProjectMass = [&](THnSparse *sparse, int ceBin, const char *name) -> TH1D *
    {
        if (sparse->GetNdimensions() <= ptAxis ||
            sparse->GetNdimensions() <= 0)
        {
            std::cerr << "Invalid sparse dimensions!" << std::endl;
            return nullptr;
        }

        // Select Mean
        sparse->GetAxis(0)->SetRange(meanBin, meanBin);

        // Select multiplicity class, if requested
        if (ceBin > 0)
        {
            if (sparse->GetNdimensions() <= multAxis)
                return nullptr;

            sparse->GetAxis(multAxis)->SetRange(ceBin, ceBin);
        }

        // Project onto pT
        TH1D *h = dynamic_cast<TH1D *>(sparse->Projection(ptAxis, "E"));

        if (h)
        {
            h->SetName(name);
            h->SetDirectory(nullptr);
        }

        // Reset axis selections
        sparse->GetAxis(0)->SetRange(0, 0);

        if (sparse->GetNdimensions() > multAxis)
            sparse->GetAxis(multAxis)->SetRange(0, 0);

        return h;
    };

    // ------------------------------------------------------------
    // EXTRACT INEL
    // ------------------------------------------------------------

    TH1D *hMB = ProjectMass(sMB, 0, "hMass_INEL");
    if (!hMB)
    {
        std::cerr << "ERROR: Cannot project INEL mass!" << std::endl;
        return;
    }

    // ------------------------------------------------------------
    // EXTRACT MULTIPLICITY-DEPENDENT RESULTS
    // ------------------------------------------------------------

    const int nClasses = ceAxis->GetNbins();

    std::vector<TH1D *> hMass(nClasses, nullptr);

    for (int i = 0; i < nClasses; ++i)
    {
        hMass[i] = ProjectMass(sMult, i + 1, Form("hMass_Mult_%02d", i));
        if (!hMass[i])
        {
            std::cerr << "ERROR: Cannot project multiplicity bin " << i + 1 << std::endl;
            return;
        }
    }

    // ------------------------------------------------------------
    // CREATE GRAPHS
    // ------------------------------------------------------------

    auto MakeGraph = [](TH1D *h, const char *name, bool removeLast) -> TGraphErrors *
    {
        TGraphErrors *graph = new TGraphErrors();
        graph->SetName(name);

        int point = 0;

        for (int b = 1; b <= h->GetNbinsX(); ++b)
        {
            const double mass = h->GetBinContent(b);
            const double error = h->GetBinError(b);

            const double pt = h->GetXaxis()->GetBinCenter(b);
            const double ptError = 0.5 * h->GetXaxis()->GetBinWidth(b);

            if (!std::isfinite(mass) || !std::isfinite(error) || mass <= 0.0)
                continue;

            if (removeLast && b == h->GetNbinsX())
                continue;
            graph->SetPoint(point, pt, mass);
            graph->SetPointError(point, ptError, error);

            ++point;
        }

        return graph;
    };

    TGraphErrors *gMB = MakeGraph(hMB, "gMass_INEL", false);
    SetGraphStyle(gMB, kBlack, 1.0, 20, 1.0, 2, 1);
    std::vector<TGraphErrors *> graphs(nClasses, nullptr);

    for (int i = 0; i < nClasses; ++i)
    {
        if (i == nClasses - 1)
            graphs[i] = MakeGraph(hMass[i], Form("gMass_Mult_%02d", i), true);
        else
            graphs[i] = MakeGraph(hMass[i], Form("gMass_Mult_%02d", i), false);
        SetGraphStyle(graphs[i], kColorsMult[i], 1.0, 20, 1.0, 2, 1);
    }

    // ------------------------------------------------------------
    // CANVAS
    // ------------------------------------------------------------

    TCanvas *cMass = new TCanvas("cMass", "Phi mass vs pT", 700, 700);
    SetPad(cMass);
    cMass->SetTicks(1, 1);

    const double ptMin = 0.0;
    const double ptMax = 15.0;

    TH1D *frame = new TH1D("frameMass", "", 100, ptMin, ptMax);
    SetHistStyle(frame, kWhite, 0.0, 20, 0.5, 1, 1);
    frame->GetXaxis()->SetTitle("#it{p}_{T} (GeV/#it{c})");
    frame->GetYaxis()->SetTitle("Mass (GeV/#it{c}^{2})");
    frame->GetYaxis()->SetTitleOffset(1.6);
    frame->GetYaxis()->SetRangeUser(massMin, massMax);
    frame->Draw("AXIS");

    TLine *pdgLine = new TLine(ptMin, pdgMass, ptMax, pdgMass);
    pdgLine->SetLineColor(kBlack);
    pdgLine->SetLineStyle(2);
    pdgLine->SetLineWidth(2);
    pdgLine->Draw("SAME");

    for (int i = 0; i < nClasses; ++i)
    {
        graphs[i]->Draw("P E SAME");
    }

    // INEL on top
    gMB->Draw("P E SAME");

    // ------------------------------------------------------------
    // LEGEND
    // ------------------------------------------------------------

    TLegend *legend = new TLegend(0.19, 0.2, 0.94, 0.35);

    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->SetTextFont(42);
    legend->SetTextSize(0.035);
    legend->SetNColumns(4);

    for (int i = 0; i < nClasses; ++i)
    {
        std::string label = ceAxis->GetBinLabel(i + 1);

        if (label.empty())
        {
            label = Form("%.0f-%.0f%%", ceAxis->GetBinLowEdge(i + 1), ceAxis->GetBinUpEdge(i + 1));
        }
        legend->AddEntry(graphs[i], label.c_str(), "p");
    }

    legend->AddEntry(gMB, "INEL", "p");
    legend->AddEntry(pdgLine, "PDG Mass", "l");
    legend->Draw();

    // ------------------------------------------------------------
    // ALICE LABELS
    // ------------------------------------------------------------

    TLatex latex;
    latex.SetNDC();
    latex.SetTextFont(42);

    latex.SetTextSize(0.05);
    latex.DrawLatex(0.22, 0.87, "#bf{ALICE}");
    latex.DrawLatex(0.75, 0.87, "#phi(1020)");

    latex.SetTextSize(0.035);
    latex.DrawLatex(0.22, 0.81, "pp, #sqrt{#it{s}} = 13.6 TeV");
    latex.DrawLatex(0.22, 0.75, "|#it{y}| < 0.5");

    // ------------------------------------------------------------
    // SAVE
    // ------------------------------------------------------------

    cMass->Modified();
    cMass->Update();

    cMass->SaveAs("../figures/Mass_Phi.pdf");

    std::cout << "\nMass plot successfully created!"
              << std::endl;

    std::cout << "Saved: Mass_phi.pdf and Mass_phi.png"
              << std::endl;
}
