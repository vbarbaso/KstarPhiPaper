#include <TFile.h>
#include <TH1.h>
#include "../include/StyleProposal.h"

void DrawEventLoss(const std::string PhiFile = "../inputs/Phi_136/inelgr0/PAR.root",
                       const std::string KstarFile = "../inputs/Kstar0_136/EventSignalLoss.root")
{
    TH1::AddDirectory(kFALSE);
    gStyle->SetOptStat(0);

    TFile *filePhi = TFile::Open(PhiFile.c_str());
    if (!filePhi || filePhi->IsZombie())
    {
        Printf("Error: Cannot open Phi file '%s'!", PhiFile.c_str());
        return;
    }

    TH1D *hPhiEventLoss = dynamic_cast<TH1D *>(filePhi->Get("Correction/EventLoss/hEventLossNew"));
    TH1D *hPhiEventLossMB = dynamic_cast<TH1D *>(filePhi->Get("Correction/EventLoss/hEventLossMBNew"));
    std::vector<TH1D *> hPhiEventLosses(11, nullptr);
    std::vector<TH1D *> hPhiSignalLosses(11, nullptr);

    for (int i = 0; i < 11; ++i)
    {
        if (i == 0)
        {
            hPhiEventLosses[i] = new TH1D("hEventLossMB", "Event Loss for MB", 1, 0.4, 15);
            hPhiEventLosses[i]->SetBinContent(1, hPhiEventLossMB->GetBinContent(1));
            hPhiEventLosses[i]->SetBinError(1, hPhiEventLossMB->GetBinError(1));
            hPhiSignalLosses[i] = dynamic_cast<TH1D *>(filePhi->Get("Correction/SignalLoss/hSignalLossMB_New"));
        }
        else
        {
            double eventLoss = hPhiEventLoss->GetBinContent(i);
            hPhiEventLosses[i] = new TH1D(Form("hEventLoss_%02d", i), Form("Event Loss for Multiplicity Class %02d", i), 1, 0.4, 15);
            hPhiEventLosses[i]->SetBinContent(1, eventLoss);
            hPhiEventLosses[i]->SetBinError(1, hPhiEventLoss->GetBinError(i));
            hPhiSignalLosses[i] = dynamic_cast<TH1D *>(filePhi->Get(Form("Correction/SignalLoss/hSignalLoss_New_%02d", i)));
        }
    }

    TCanvas *cEventLoss = new TCanvas("cEventLoss", "Event Loss", 700, 850);
    TPad *topPad = new TPad("topPad", "", 0, 0.30, 1, 1);
    SetTopPad(topPad);
    TPad *bottomPad = new TPad("bottomPad", "", 0, 0, 1, 0.30);
    SetBottomPad(bottomPad);

    topPad->cd();

    TH1D *hFrame = new TH1D("hFrame", "", 1, 0.4, 15);
    SetTopPadHistStyle(hFrame, kWhite, 0.0, 20, 0.5, 1, 1);
    hFrame->GetYaxis()->SetRangeUser(0.301, 1.0);
    hFrame->GetXaxis()->SetRangeUser(0.4, 15.0);
    hFrame->GetXaxis()->SetTitle("FT0M (%)");
    hFrame->GetYaxis()->SetTitle("#varepsilon_{event}, #varepsilon_{signal}");
    hFrame->Draw();

    for (int i = 1; i < 11; ++i)
    {
        SetTopPadHistStyle(hPhiEventLosses[i], kColorsMult[i - 1], 1.0, 20, 1.0, 2, 2);
        SetTopPadHistStyle(hPhiSignalLosses[i], kColorsMult[i - 1], 0.7, 20, 1.0, 0, 1);
        hPhiEventLosses[i]->Draw("hist SAME");
        hPhiSignalLosses[i]->Draw("P SAME");
    }

    SetTopPadHistStyle(hPhiEventLosses[0], kBlack, 1.0, 20, 1.0, 2, 2);
    SetTopPadHistStyle(hPhiSignalLosses[0], kBlack, 0.7, 20, 1.0, 0, 1);
    hPhiEventLosses[0]->Draw("hist SAME");
    hPhiSignalLosses[0]->Draw("P SAME");

    TLegend *legend = new TLegend(0.21, 0.04, 0.95, 0.18);
    SetLegend(legend);
    legend->SetNColumns(4);
    legend->AddEntry(hPhiEventLosses[0], "#varepsilon_{event}", "l");
    legend->AddEntry(hPhiSignalLosses[0], "#varepsilon_{signal}", "pl");
    for (int i = 1; i < 11; ++i)
    {
        legend->AddEntry(hPhiSignalLosses[i], Form("%s", multiplicityClasses[i - 1].c_str()), "pl");
    }
    legend->Draw();

    TPaveText *pt = new TPaveText(0.19, 0.7, 0.92, 0.88, "NDC");
    pt->SetFillStyle(0);
    pt->SetBorderSize(0);
    pt->SetTextAlign(11);
    pt->SetTextSize(0.04);
    pt->SetTextFont(42);

    pt->AddText("#bf{ALICE}");
    pt->AddText("#phi(1020)");
    pt->AddText("pp, 13.6 TeV, |y| < 0.5");

    pt->Draw();
    pt->Paint();

    bottomPad->cd();

    TH1D *hRatioFrame = new TH1D("hRatioFrame", "", 1, 0.4, 15);
    SetRatioHistStyle(hRatioFrame, kWhite, 0.0, 20, 0.5, 1, 1);
    hRatioFrame->GetYaxis()->SetRangeUser(0.59, 1.09);
    hRatioFrame->GetXaxis()->SetRangeUser(0.4, 15.0);
    hRatioFrame->GetXaxis()->SetTitle("FT0M (%)");
    hRatioFrame->GetYaxis()->SetTitle("#varepsilon_{event} / #varepsilon_{signal}");
    hRatioFrame->Draw();

    std::vector<TH1D *> hRatios(11, nullptr);
    for (int i = 1; i <= 10; ++i)
    {
        hRatios[i] = (TH1D *)hPhiSignalLosses[i]->Clone(Form("hRatio_%02d", i));
        hRatios[i]->Reset();

        const double eventLoss = hPhiEventLoss->GetBinContent(i);
        const double eventLossErr = hPhiEventLoss->GetBinError(i);

        for (int bin = 1; bin <= hRatios[i]->GetNbinsX(); ++bin)
        {
            const double signalLoss = hPhiSignalLosses[i]->GetBinContent(bin);
            const double signalLossErr = hPhiSignalLosses[i]->GetBinError(bin);

            if (eventLoss <= 0.0 || signalLoss <= 0.0)
                continue;

            const double ratio = eventLoss / signalLoss;
            const double ratioErr = ratio * std::sqrt(std::pow(eventLossErr / eventLoss, 2) + std::pow(signalLossErr / signalLoss, 2));

            hRatios[i]->SetBinContent(bin, ratio);
            hRatios[i]->SetBinError(bin, ratioErr);
        }

        SetTopPadHistStyle(hRatios[i], kColorsMult[i - 1], 0.7, 20, 1.0, 2, 1);
        hRatios[i]->Draw("P SAME");
    }

    // Draw the ratio for MB (multiplicity class 0)
    Printf("Info: Calculating ratio for multiplicity class 0 (MB)");
    hRatios[0] = (TH1D *)hPhiSignalLosses[0]->Clone("hRatio_0");
    hRatios[0]->Reset();
    for (int bin = 1; bin <= hRatios[0]->GetNbinsX(); ++bin)
    {
        double eventLoss = hPhiEventLosses[0]->GetBinContent(1);
        double signalLoss = hPhiSignalLosses[0]->GetBinContent(bin);
        double ratio = eventLoss / signalLoss;
        hRatios[0]->SetBinContent(bin, ratio);
        hRatios[0]->SetBinError(bin, ratio * std::sqrt(std::pow(hPhiEventLosses[0]->GetBinError(1) / eventLoss, 2) + std::pow(hPhiSignalLosses[0]->GetBinError(bin) / signalLoss, 2)));
    }
    SetTopPadHistStyle(hRatios[0], kBlack, 0.7, 20, 1.0, 2, 1);
    hRatios[0]->Draw("P SAME");

    DrawUnityLine(0.4, 15.0);

    // ================================================================
    // K*0 event-loss and signal-loss ratios
    // ================================================================

    TFile *fileKstar = TFile::Open(KstarFile.c_str(), "READ");

    if (!fileKstar || fileKstar->IsZombie())
    {
        Printf("ERROR: Cannot open K*0 file '%s'!", KstarFile.c_str());
        return;
    }

    constexpr int nClasses = 11;

    std::vector<TH1F *> hKstarEventLosses(nClasses, nullptr);
    std::vector<TH1F *> hKstarSignalLosses(nClasses, nullptr);
    std::vector<TH1F *> hKstarRatios(nClasses, nullptr);

    for (int i = 0; i < nClasses; ++i)
    {
        hKstarEventLosses[i] = dynamic_cast<TH1F *>(fileKstar->Get(Form("hEventLoss_%d", i)));
        hKstarSignalLosses[i] = dynamic_cast<TH1F *>(fileKstar->Get(Form("hSignalLoss_%d", i)));

        if (!hKstarEventLosses[i] || !hKstarSignalLosses[i])
        {
            Printf("ERROR: Missing K*0 histogram for class %d.", i);
            fileKstar->Close();
            delete fileKstar;
            return;
        }
    }

    // ================================================================
    // Calculate event-loss / signal-loss ratios
    // ================================================================

    for (int i = 0; i < nClasses; ++i)
    {
        hKstarRatios[i] = dynamic_cast<TH1F *>(hKstarSignalLosses[i]->Clone(Form("hKstarRatio_%02d", i)));
        hKstarRatios[i]->Reset();

        const double eventLoss = hKstarEventLosses[i]->GetBinContent(1);
        const double eventLossErr = hKstarEventLosses[i]->GetBinError(1);

        for (int bin = 1; bin <= hKstarRatios[i]->GetNbinsX(); ++bin)
        {
            const double signalLoss = hKstarSignalLosses[i]->GetBinContent(bin);
            const double signalLossErr = hKstarSignalLosses[i]->GetBinError(bin);

            if (!std::isfinite(eventLoss) || !std::isfinite(signalLoss) || eventLoss <= 0.0 || signalLoss <= 0.0)
                continue;

            const double ratio = eventLoss / signalLoss;
            const double ratioErr = ratio * std::sqrt(std::pow(eventLossErr / eventLoss, 2) + std::pow(signalLossErr / signalLoss, 2));

            hKstarRatios[i]->SetBinContent(bin, ratio);
            hKstarRatios[i]->SetBinError(bin, ratioErr);
        }
    }

    // ================================================================
    // Canvas and pads -- same layout as PaperFigures()
    // ================================================================

    TCanvas *cKstarEventLoss = new TCanvas("cKstarEventLoss", "K*0 Event Loss and Signal Loss", 700, 850);

    TPad *topPadKstar = new TPad("topPadKstar", "", 0, 0.30, 1, 1);
    SetTopPad(topPadKstar);
    topPadKstar->Draw();

    TPad *bottomPadKstar = new TPad("bottomPadKstar", "", 0, 0, 1, 0.30);
    SetBottomPad(bottomPadKstar);
    bottomPadKstar->Draw();

    // ================================================================
    // Top pad
    // ================================================================

    topPadKstar->cd();

    TH1D *hFrameKstar = new TH1D("hFrameKstar", "", 1, 0.0, 20.0);

    SetTopPadHistStyle(hFrameKstar, kWhite, 0.0, 20, 0.5, 1, 1);
    hFrameKstar->GetYaxis()->SetRangeUser(0.301, 1.0);
    hFrameKstar->GetXaxis()->SetRangeUser(0.0, 20.0);
    hFrameKstar->GetXaxis()->SetTitle("FT0M (*%*)");
    hFrameKstar->GetYaxis()->SetTitle("#varepsilon_{event}, #varepsilon_{signal}");
    hFrameKstar->Draw();

    for (int i = 1; i < nClasses; ++i)
    {
        SetTopPadHistStyle(hKstarEventLosses[i], kColorsMult[i - 1], 1.0, 20, 1.0, 2, 2);
        SetTopPadHistStyle(hKstarSignalLosses[i], kColorsMult[i - 1], 0.7, 20, 1.0, 2, 1);

        hKstarEventLosses[i]->Draw("hist SAME");
        hKstarSignalLosses[i]->Draw("P SAME");
    }

    SetTopPadHistStyle(hKstarEventLosses[0], kBlack, 1.0, 20, 1.0, 2, 2);
    SetTopPadHistStyle(hKstarSignalLosses[0], kBlack, 0.7, 20, 1.0, 2, 1);

    hKstarEventLosses[0]->Draw("hist SAME");
    hKstarSignalLosses[0]->Draw("P SAME");

    // ================================================================
    // Legend
    // ================================================================

    TLegend *legendKstar = new TLegend(0.21, 0.04, 0.95, 0.18);
    SetLegend(legendKstar);
    legendKstar->SetNColumns(4);

    legendKstar->AddEntry(hKstarEventLosses[0], "#varepsilon_{event}", "l");
    legendKstar->AddEntry(hKstarSignalLosses[0], "#varepsilon_{signal}", "pl");

    for (int i = 1; i < nClasses; ++i)
    {
        legendKstar->AddEntry(hKstarSignalLosses[i], multiplicityClasses[i - 1].c_str(), "pl");
    }
    legendKstar->Draw();

    // ================================================================
    // ALICE annotation
    // ================================================================

    TPaveText *ptKstar = new TPaveText(0.19, 0.7, 0.92, 0.88, "NDC");
    ptKstar->SetFillStyle(0);
    ptKstar->SetBorderSize(0);
    ptKstar->SetTextAlign(11);
    ptKstar->SetTextSize(0.04);
    ptKstar->SetTextFont(42);

    ptKstar->AddText("#bf{ALICE}");
    ptKstar->AddText("K*^{0}(892)");
    ptKstar->AddText("pp, 13.6 TeV, |y| < 0.5");
    ptKstar->Draw();

    // ================================================================
    // Bottom pad: ratio
    // ================================================================

    bottomPadKstar->cd();

    TH1D *hRatioFrameKstar = new TH1D("hRatioFrameKstar", "", 1, 0.0, 20.0);
    SetRatioHistStyle(hRatioFrameKstar, kWhite, 0.0, 20, 0.5, 1, 1);
    hRatioFrameKstar->GetYaxis()->SetRangeUser(0.59, 1.09);
    hRatioFrameKstar->GetXaxis()->SetRangeUser(0.4, 20.0);
    hRatioFrameKstar->GetXaxis()->SetTitle("FT0M (*%*)");
    hRatioFrameKstar->GetYaxis()->SetTitle("#varepsilon_{event} / #varepsilon_{signal}");

    hRatioFrameKstar->Draw();

    for (int i = 1; i < nClasses; ++i)
    {
        SetTopPadHistStyle(hKstarRatios[i], kColorsMult[i - 1], 0.7, 20, 1.0, 2, 1);
        hKstarRatios[i]->Draw("P SAME");
    }

    SetTopPadHistStyle(hKstarRatios[0], kBlack, 0.7, 20, 1.0, 2, 1);
    hKstarRatios[0]->Draw("P SAME");

    DrawUnityLine(0.0, 20.0);

    cKstarEventLoss->cd();
    cKstarEventLoss->Update();

    // Save the canvas as a PDF
    cKstarEventLoss->SaveAs("../figures/EventSignalLoss_Kstar.pdf");
    cEventLoss->SaveAs("../figures/EventSignalLoss_Phi.pdf");

    // ================================================================
    // Phi vs Kstar comparison
    // ================================================================

    // Rebin a histogram to the binning of the coarser histogram.
    // Bin contents are calculated as overlap-weighted averages.
    // Bin errors are propagated assuming independent source bins.

    auto RebinToCommon = [](TH1 *hSource, TH1 *hCoarse,
                            const char *name) -> TH1D *
    {
        const int nCoarse = hCoarse->GetNbinsX();
        const double xmin = std::max(hSource->GetXaxis()->GetBinLowEdge(1), hCoarse->GetXaxis()->GetBinLowEdge(1));
        const double xmax = std::min(hSource->GetXaxis()->GetBinUpEdge(hSource->GetNbinsX()), hCoarse->GetXaxis()->GetBinUpEdge(nCoarse));

        if (xmin >= xmax)
            return nullptr;

        // Construct common bin edges from the coarser histogram.
        std::vector<double> edges = {xmin};

        for (int b = 1; b <= nCoarse; ++b)
        {
            const double edge = hCoarse->GetXaxis()->GetBinUpEdge(b);

            if (edge > xmin && edge < xmax)
                edges.push_back(edge);
        }

        edges.push_back(xmax);

        const int nBins = static_cast<int>(edges.size()) - 1;

        TH1D *hRebinned = new TH1D(name, "", nBins, edges.data());
        hRebinned->SetDirectory(nullptr);

        for (int b = 1; b <= nBins; ++b)
        {
            const double binLow = edges[b - 1];
            const double binHigh = edges[b];

            double weightedContent = 0.0;
            double weightedError2 = 0.0;
            double totalWeight = 0.0;

            for (int j = 1; j <= hSource->GetNbinsX(); ++j)
            {
                const double sourceLow = hSource->GetXaxis()->GetBinLowEdge(j);
                const double sourceHigh = hSource->GetXaxis()->GetBinUpEdge(j);
                const double overlap = std::max(0.0, std::min(binHigh, sourceHigh) - std::max(binLow, sourceLow));

                if (overlap <= 0.0)
                    continue;

                const double content = hSource->GetBinContent(j);
                const double error = hSource->GetBinError(j);

                if (!std::isfinite(content) ||
                    !std::isfinite(error))
                    continue;

                weightedContent += content * overlap;
                weightedError2 += std::pow(error * overlap, 2);
                totalWeight += overlap;
            }

            if (totalWeight <= 0.0)
                continue;

            hRebinned->SetBinContent(b, weightedContent / totalWeight);
            hRebinned->SetBinError(b, std::sqrt(weightedError2) / totalWeight);
        }

        return hRebinned;
    };

    // ================================================================
    // Create common-binning histograms
    // ================================================================

    std::vector<TH1D *> hPhiCommon(nClasses, nullptr);
    std::vector<TH1D *> hKstarCommon(nClasses, nullptr);
    std::vector<TH1D *> hPhiToKstarRatios(nClasses, nullptr);

    for (int i = 0; i < nClasses; ++i)
    {
        // Select the histogram with fewer bins as the reference.
        TH1 *hCoarse = (hRatios[i]->GetNbinsX() <= hKstarRatios[i]->GetNbinsX()) ? (TH1 *)hRatios[i] : (TH1 *)hKstarRatios[i];

        hPhiCommon[i] = RebinToCommon(hRatios[i], hCoarse, Form("hPhiCommon_%02d", i));
        hKstarCommon[i] = RebinToCommon(hKstarRatios[i], hCoarse, Form("hKstarCommon_%02d", i));

        if (!hPhiCommon[i] || !hKstarCommon[i])
        {
            Printf("ERROR: Cannot create common binning for class %d", i);
            return;
        }

        // Calculate Phi / Kstar ratio using common bins.
        hPhiToKstarRatios[i] = (TH1D *)hPhiCommon[i]->Clone(Form("hPhiToKstarRatio_%02d", i));
        hPhiToKstarRatios[i]->Reset();

        for (int bin = 1; bin <= hPhiToKstarRatios[i]->GetNbinsX(); ++bin)
        {
            const double phi = hPhiCommon[i]->GetBinContent(bin);
            const double phiErr = hPhiCommon[i]->GetBinError(bin);

            const double kstar = hKstarCommon[i]->GetBinContent(bin);
            const double kstarErr = hKstarCommon[i]->GetBinError(bin);

            if (phi <= 0.0 || kstar <= 0.0)
                continue;

            const double ratio = phi / kstar;
            const double ratioErr = ratio * std::sqrt(std::pow(phiErr / phi, 2) + std::pow(kstarErr / kstar, 2));

            hPhiToKstarRatios[i]->SetBinContent(bin, ratio);
            hPhiToKstarRatios[i]->SetBinError(bin, ratioErr);
        }
    }

    TCanvas *cCompareRatios = new TCanvas("cCompareRatios", "Phi vs Kstar comparison", 700, 850);
    TPad *topCompare = new TPad("topCompare", "", 0, 0.30, 1, 1);
    SetTopPad(topCompare);
    topCompare->Draw();

    TPad *bottomCompare = new TPad("bottomCompare", "", 0, 0, 1, 0.30);
    SetBottomPad(bottomCompare);
    bottomCompare->Draw();

    // ================================================================
    // Top pad: Phi and Kstar ratios
    // ================================================================

    topCompare->cd();

    TH1D *hFrameCompare = new TH1D("hFrameCompare", "", 1, 0.0, 15.0);
    SetTopPadHistStyle(hFrameCompare, kWhite, 0.0, 20, 0.5, 1, 1);
    hFrameCompare->GetYaxis()->SetRangeUser(0.655, 1.145);
    hFrameCompare->GetXaxis()->SetRangeUser(0.4, 15.0);
    hFrameCompare->GetXaxis()->SetTitle("p_{T} (GeV/c)");
    hFrameCompare->GetYaxis()->SetTitle("#varepsilon_{event} / #varepsilon_{signal}");
    hFrameCompare->Draw();

    for (int i = 0; i < nClasses; ++i)
    {
        const int color = (i == 0) ? kBlack : kColorsMult[i - 1];

        // Kstar: filled markers
        SetTopPadHistStyle(hKstarCommon[i], color, 0.7, 20, 1.0, 2, 1);
        hKstarCommon[i]->Draw("P E SAME");

        // Phi: open markers
        SetTopPadHistStyle(hPhiCommon[i], color, 1.0, 24, 1.0, 2, 1);
        hPhiCommon[i]->Draw("P E SAME");
    }

    // Legend
    TLegend *legCompare = new TLegend(0.20, 0.04, 0.95, 0.18);
    SetLegend(legCompare);
    legCompare->SetNColumns(4);
    legCompare->AddEntry(hKstarCommon[0], "K*^{0}(892)", "p");
    legCompare->AddEntry(hPhiCommon[0], "#phi(1020)", "p");

    for (int i = 1; i < nClasses; ++i)
        legCompare->AddEntry(hKstarCommon[i], multiplicityClasses[i - 1].c_str(), "p");

    legCompare->Draw();

    TPaveText *ptCompare = new TPaveText(0.19, 0.7, 0.92, 0.88, "NDC");

    ptCompare->SetFillStyle(0);
    ptCompare->SetBorderSize(0);
    ptCompare->SetTextAlign(11);
    ptCompare->SetTextSize(0.04);
    ptCompare->SetTextFont(42);

    ptCompare->AddText("#bf{ALICE}");
    ptCompare->AddText("#phi(1020) and K*^{0}(892)");
    ptCompare->AddText("pp, 13.6 TeV, |y| < 0.5");
    ptCompare->Draw();

    // ================================================================
    // Bottom pad: Phi / Kstar
    // ================================================================

    bottomCompare->cd();

    TH1D *hFrameRatioCompare = new TH1D("hFrameRatioCompare", "", 1, 0.0, 15.0);
    SetRatioHistStyle(hFrameRatioCompare, kWhite, 0.0, 20, 0.5, 1, 1);
    hFrameRatioCompare->GetYaxis()->SetRangeUser(0.85, 1.15);
    hFrameRatioCompare->GetXaxis()->SetRangeUser(0.0, 15.0);
    hFrameRatioCompare->GetXaxis()->SetTitle("p_{T} (GeV/c)");
    hFrameRatioCompare->GetYaxis()->SetTitle("#phi / K*^{0}");
    hFrameRatioCompare->Draw();

    for (int i = 0; i < nClasses; ++i)
    {
        const int color = (i == 0) ? kBlack : kColorsMult[i - 1];

        SetTopPadHistStyle(hPhiToKstarRatios[i], color, 1.0, 20, 1.0, 2, 1);
        hPhiToKstarRatios[i]->Draw("P E SAME");
    }

    DrawUnityLine(0.0, 15.0);

    cCompareRatios->cd();
    cCompareRatios->Update();

    cCompareRatios->SaveAs("../figures/EventSignalLoss_Comparison.pdf");

    // ================================================================
    // Combined Event Loss and Signal Loss: K*0 (left) and Phi (right)
    // ================================================================

    gStyle->SetOptStat(0);
    gStyle->SetLineScalePS(2.0);

    TCanvas *cCombined = new TCanvas("cCombinedEventLoss", "Combined Event and Signal Loss", 1300, 850);

    // ------------------------------------------------------------
    // Canvas layout: four pads
    // ------------------------------------------------------------

    TPad *topK = new TPad("topK_eventloss", "", 0.0, 0.30, 0.5, 1.0);
    TPad *botK = new TPad("botK_eventloss", "", 0.0, 0.00, 0.5, 0.30);

    TPad *topPhi = new TPad("topPhi_eventloss", "", 0.5, 0.30, 1.0, 1.0);
    TPad *botPhi = new TPad("botPhi_eventloss", "", 0.5, 0.00, 1.0, 0.30);

    // Top pads
    topK->SetBottomMargin(0.00);
    topK->SetTopMargin(0.03);
    topK->SetLeftMargin(0.16);
    topK->SetRightMargin(0.00);
    topK->SetTickx();
    topK->SetTicky();

    topPhi->SetBottomMargin(0.00);
    topPhi->SetTopMargin(0.03);
    topPhi->SetLeftMargin(0.0);
    topPhi->SetRightMargin(0.16);
    topPhi->SetTickx();
    topPhi->SetTicky();

    // Bottom pads
    botK->SetTopMargin(0.00);
    botK->SetBottomMargin(0.35);
    botK->SetLeftMargin(0.16);
    botK->SetRightMargin(0.00);
    botK->SetTickx();
    botK->SetTicky();

    botPhi->SetTopMargin(0.00);
    botPhi->SetBottomMargin(0.35);
    botPhi->SetLeftMargin(0.0);
    botPhi->SetRightMargin(0.16);
    botPhi->SetTickx();
    botPhi->SetTicky();

    topK->Draw();
    botK->Draw();
    topPhi->Draw();
    botPhi->Draw();

    // ------------------------------------------------------------
    // Common drawing function
    // ------------------------------------------------------------

    auto DrawEventLossPanel =
        [&](const auto &eventLosses,
            const auto &signalLosses,
            const auto &ratios,
            TPad *top,
            TPad *bottom,
            double xmin,
            double xmax,
            bool leftPanel,
            const char *particle)
    {
        const int n = 11;

        // ========================================================
        // TOP: Event loss and signal loss
        // ========================================================

        top->cd();
        TH1D *frame = new TH1D(Form("frame_eventloss_%s", particle), "", 100, xmin, xmax);
        SetTopPadHistStyle(frame, kWhite, 0., 20, .7, 1, 1);
        frame->GetXaxis()->SetTitle("");
        frame->GetXaxis()->SetLabelSize(0.);
        frame->GetYaxis()->SetRangeUser(0.30, 1.0);
        frame->GetYaxis()->SetTitleOffset(1.15);

        if (leftPanel)
        {
            frame->GetYaxis()->SetTitle("#varepsilon_{event}, #varepsilon_{signal}");
            frame->GetYaxis()->SetLabelSize(0.05);
        }
        else
        {
            frame->GetYaxis()->SetTitle("");
            frame->GetYaxis()->SetLabelSize(0.);
        }

        frame->Draw();

        // Event-loss horizontal lines and signal-loss points
        std::vector<TLine *> eventLines;

        for (int i = 0; i < n; ++i)
        {
            const int color = (i == 0) ? kBlack : kColorsMult[i - 1];

            const double eventLoss = eventLosses[i]->GetBinContent(1);
            const double eventLossErr = eventLosses[i]->GetBinError(1);

            // Event loss: constant for each multiplicity class
            TLine *line = new TLine(0.4, eventLoss, xmax, eventLoss);
            line->SetLineColor(color);
            line->SetLineWidth(2);
            line->SetLineStyle(2);
            line->Draw("SAME");

            eventLines.push_back(line);

            // Signal loss: pT-dependent histogram
            SetTopPadHistStyle(signalLosses[i], color, 1.0, 20, 1.0, 2, 1);
            signalLosses[i]->Draw("P E SAME");
        }

        signalLosses[0]->Draw("P E SAME");

        // --------------------------------------------------------
        // Legend
        // --------------------------------------------------------

        TLegend *leg = new TLegend(0.02, 0.025, 0.82, 0.22);

        SetLegend(leg);
        leg->SetNColumns(4);
        leg->SetTextSize(0.045);

        for (int i = 1; i < n; ++i)
        {
            leg->AddEntry(signalLosses[i], multiplicityClasses[i - 1].c_str(), "p");
        }

        leg->AddEntry(signalLosses[0], "0-100%", "p");
        leg->AddEntry(eventLines[0], "#varepsilon_{event}", "l");

        if (!leftPanel)
            leg->Draw();

        // --------------------------------------------------------
        // Particle labels
        // --------------------------------------------------------

        TLatex latex;
        latex.SetNDC();
        latex.SetTextFont(42);

        if (leftPanel)
        {
            latex.SetTextSize(0.055);
            latex.DrawLatex(0.78, 0.87, "K*^{0}(892)");
            latex.SetTextSize(0.065);
            latex.DrawLatex(0.22, 0.87, "#bf{ALICE}");
            latex.SetTextSize(0.045);
            latex.DrawLatex(0.22, 0.805, "pp, #sqrt{#it{s}} = 13.6 TeV");
            latex.DrawLatex(0.22, 0.73, "|#it{y}| < 0.5");
        }
        else
        {
            latex.SetTextSize(0.055);
            latex.DrawLatex(0.64, 0.87, "#phi(1020)");
        }

        // ========================================================
        // BOTTOM: Event loss / signal loss
        // ========================================================

        bottom->cd();

        TH1D *ratioFrame = new TH1D(Form("ratio_eventloss_%s", particle), "", 100, xmin, xmax);
        SetRatioHistStyle(ratioFrame, kWhite, 1., 20, .8, 1, 1);
        ratioFrame->GetXaxis()->SetTitle("#it{p}_{T} (GeV/#it{c})");
        ratioFrame->GetXaxis()->SetRangeUser(xmin, xmax);
        ratioFrame->GetYaxis()->SetTitle("#varepsilon_{event} / #varepsilon_{signal}");
        ratioFrame->GetYaxis()->SetTitleSize(0.15);
        ratioFrame->GetYaxis()->SetTitleOffset(0.5);
        ratioFrame->GetYaxis()->SetRangeUser(0.55, 1.15);
        ratioFrame->GetYaxis()->SetNdivisions(505);

        if (!leftPanel)
        {
            ratioFrame->GetYaxis()->SetTitle("");
            ratioFrame->GetYaxis()->SetLabelSize(0.);
        }

        ratioFrame->Draw();

        for (int i = 0; i < n; ++i)
        {
            const int color = (i == 0) ? kBlack : kColorsMult[i - 1];

            SetTopPadHistStyle(ratios[i], color, 1.0, 20, 1.0, 2, 1);
            ratios[i]->Draw("P E SAME");
        }

        DrawUnityLine(xmin, xmax);
    };

    // ------------------------------------------------------------
    // Draw both particles
    // ------------------------------------------------------------

    // K*0: left panel
    DrawEventLossPanel(
        hKstarEventLosses,
        hKstarSignalLosses,
        hKstarRatios,
        topK,
        botK,
        0.0,
        21.0,
        true,
        "Kstar");

    // Phi: right panel
    DrawEventLossPanel(
        hPhiEventLosses,
        hPhiSignalLosses,
        hRatios,
        topPhi,
        botPhi,
        0.4,
        15.0,
        false,
        "Phi");

    // ------------------------------------------------------------
    // Save
    // ------------------------------------------------------------

    cCombined->cd();
    cCombined->Update();

    cCombined->SaveAs("../figures/EventSignalLoss_Combined.pdf");
}