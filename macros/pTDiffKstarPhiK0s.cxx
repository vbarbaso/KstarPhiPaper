#include <iostream>
#include <cmath>
#include "../include/StyleProposal.h"
#include "../include/YieldMean.C"
#include "../include/style.h"
using namespace std;

Double_t FuncLavy(Double_t *x, Double_t *par)
{
    Double_t p = (par[0] - 1) * (par[0] - 2) * par[1] * x[0] /
                 (((pow((1 + (((sqrt((par[2] * par[2]) + (x[0] * x[0]))) - par[2]) / (par[0] * par[3]))), par[0]) *
                    (par[0] * par[3] * ((par[0] * par[3]) + (par[2] * (par[0] - 2)))))));
    return (p);
}

TFile *OpenFile(const string &path)
{
    TFile *f = new TFile(path.c_str(), "read");
    if (f->IsZombie())
    {
        cout << "Error: File not found: " << path << endl;
        return nullptr;
    }
    return f;
}

struct RatioPanelData
{
    TH1F *hRatioHM_stat;
    TH1F *hRatioHM_sys;
    TH1F *hRatioHM_Uncorr;
    TH1F *hRatioLM_stat;
    TH1F *hRatioLM_sys;
    TH1F *hRatioLM_Uncorr;
    TH1F *hDoubleRatioStat;
    TH1F *hDoubleRatioSys;
    TH1F *hSignificance;
};

struct PanelAnnotations
{
    double labelX;
    double labelY;
    int legendKind; // 0: none, 1: ALICE + system info, 2: multiplicity legend
    double legendX1;
    double legendY1;
    double legendX2;
    double legendY2;
};

void pTDiffKstarPhiK0s()
{
    gStyle->SetOptStat(0);

    // ---------------------------------------------------------
    // Open input files (using paths from pT_differentialRatio_KstarPhi.cxx & K0s files)
    // ---------------------------------------------------------
    TFile *fKstar = OpenFile("../inputs/Kstar0_136/KstarSpectra.root");
    TFile *fPhi = OpenFile("../inputs/Phi_136/inelgr0/PhiAnalysisResults.root");
    TFile *fKshort = OpenFile("../inputs/K0s_Run3_Results/Spectra_K0Short.root");

    if (!fKstar || !fPhi || !fKshort)
        return;

    // K*(892)0 histograms
    TH1F *hKstar_statHM = (TH1F *)fKstar->Get("SpectraStat_0_1");
    TH1F *hKstar_sysHM = (TH1F *)fKstar->Get("SpectraSys_0_1");
    TH1F *hKstar_sysUncorrHM = (TH1F *)fKstar->Get("SpectraUncorrSys_0_1");

    TH1F *hKstar_statLM = (TH1F *)fKstar->Get("SpectraStat_70_100");
    TH1F *hKstar_sysLM = (TH1F *)fKstar->Get("SpectraSys_70_100");
    TH1F *hKstar_sysUncorrLM = (TH1F *)fKstar->Get("SpectraUncorrSys_70_100");

    // Phi(1020) histograms
    TH1F *hPhi_statHM = (TH1F *)fPhi->Get("Spectra/01/hStat");
    TH1F *hPhi_sysHM = (TH1F *)fPhi->Get("Spectra/01/hSys");
    TH1F *hPhi_sysUncorrHM = (TH1F *)fPhi->Get("Spectra/01/hSysUncorr");

    TH1F *hPhi_statLM = (TH1F *)fPhi->Get("Spectra/10/hStat");
    TH1F *hPhi_sysLM = (TH1F *)fPhi->Get("Spectra/10/hSys");
    TH1F *hPhi_sysUncorrLM = (TH1F *)fPhi->Get("Spectra/10/hSysUncorr");

    // K0s histograms
    TH1F *hKshort_statHM = (TH1F *)fKshort->Get("hK0s_0_1");
    TH1F *hKshort_sysHM = (TH1F *)fKshort->Get("hK0sSyst_0_1");
    TH1F *hKshort_sysUncorrHM = (TH1F *)fKshort->Get("hK0sSyst_0_1");

    TH1F *hKshort_statLM = (TH1F *)fKshort->Get("hK0s_70_100");
    TH1F *hKshort_sysLM = (TH1F *)fKshort->Get("hK0sSyst_70_100");
    TH1F *hKshort_sysUncorrLM = (TH1F *)fKshort->Get("hK0sSyst_70_100");

    // ---------------------------------------------------------
    // Fit K0s spectra with Levy-Tsallis
    // ---------------------------------------------------------
    TF1 *fitFcn1 = new TF1("fitfunc", FuncLavy, 0.0, 10.0, 4);
    fitFcn1->SetParameter(0, 4.6);
    fitFcn1->SetParameter(1, 0.2);
    fitFcn1->SetParameter(2, 0.493677);
    fitFcn1->SetParameter(3, 0.18);
    fitFcn1->SetParNames("n", "dn/dy", "mass", "T");

    TF1 *fitFcn2 = new TF1("fitfunc2", FuncLavy, 0.0, 10.0, 4);
    fitFcn2->SetParameter(0, 4.6);
    fitFcn2->SetParameter(1, 0.2);
    fitFcn2->SetParameter(2, 0.493677);
    fitFcn2->SetParameter(3, 0.18);
    fitFcn2->SetParNames("n", "dn/dy", "mass", "T");

    Double_t min = 0.0, max = 10.0, loprecision = 0.001, hiprecision = 0.5;
    Double_t minfit = 0.1, maxfit = 10.0;
    Option_t *opt = "RI0+";
    TString logfilename = "log.root";

    YieldMean(hKshort_statHM, hKshort_sysHM, fitFcn1, min, max, loprecision, hiprecision, opt, logfilename, minfit, maxfit);
    YieldMean(hKshort_statLM, hKshort_sysLM, fitFcn2, min, max, loprecision, hiprecision, opt, logfilename, minfit, maxfit);

    fitFcn1->SetNpx(500);
    fitFcn2->SetNpx(500);

    // ---------------------------------------------------------
    // Helper lambdas for K0s bin matching & ratio calculation
    // ---------------------------------------------------------
    auto getKaonErr = [&](TH1F *hErr, double xLow, double xHigh) -> double
    {
        const double eps = 1e-6;
        const int nBins = hErr->GetNbinsX();
        const double kaonMin = hErr->GetBinLowEdge(1);
        const double kaonMax = hErr->GetBinLowEdge(nBins) + hErr->GetBinWidth(nBins);

        if (xLow < kaonMin - eps || xHigh > kaonMax + eps)
            return hErr->GetBinError(nBins);

        for (int ibin = 1; ibin <= nBins; ++ibin)
        {
            double kaonLow = hErr->GetBinLowEdge(ibin);
            double kaonHigh = kaonLow + hErr->GetBinWidth(ibin);
            if (std::abs(xLow - kaonLow) < eps && std::abs(xHigh - kaonHigh) < eps)
                return hErr->GetBinError(ibin);
        }

        double sumErr = 0.0;
        int nOverlap = 0;
        for (int ibin = 1; ibin <= nBins; ++ibin)
        {
            double kaonLow = hErr->GetBinLowEdge(ibin);
            double kaonHigh = kaonLow + hErr->GetBinWidth(ibin);
            if (kaonHigh > xLow + eps && kaonLow < xHigh - eps)
            {
                sumErr += hErr->GetBinError(ibin);
                ++nOverlap;
            }
        }
        if (nOverlap > 0)
            return sumErr / nOverlap;

        return hErr->GetBinError(nBins);
    };

    auto getKaonYield = [&](TH1F *hKaon, TF1 *fitFcn, double xLow, double xHigh) -> double
    {
        const double eps = 1e-6;
        const int nBins = hKaon->GetNbinsX();
        for (int ibin = 1; ibin <= nBins; ++ibin)
        {
            double kaonLow = hKaon->GetBinLowEdge(ibin);
            double kaonHigh = kaonLow + hKaon->GetBinWidth(ibin);
            if (std::abs(xLow - kaonLow) < eps && std::abs(xHigh - kaonHigh) < eps)
                return hKaon->GetBinContent(ibin);
        }
        return fitFcn->Eval(0.5 * (xLow + xHigh));
    };

    auto computeRatios = [&](const char *tag,
                             TH1F *hNum_statHM, TH1F *hNum_sysHM, TH1F *hNum_sysUncorrHM,
                             TH1F *hNum_statLM, TH1F *hNum_sysLM, TH1F *hNum_sysUncorrLM) -> RatioPanelData
    {
        RatioPanelData out;
        out.hRatioHM_stat = (TH1F *)hNum_statHM->Clone(Form("h%sRatioHM_stat", tag));
        out.hRatioHM_sys = (TH1F *)hNum_sysHM->Clone(Form("h%sRatioHM_sys", tag));
        out.hRatioHM_Uncorr = (TH1F *)hNum_sysUncorrHM->Clone(Form("h%sRatioHM_Uncorr", tag));

        out.hRatioLM_stat = (TH1F *)hNum_statLM->Clone(Form("h%sRatioLM_stat", tag));
        out.hRatioLM_sys = (TH1F *)hNum_sysLM->Clone(Form("h%sRatioLM_sys", tag));
        out.hRatioLM_Uncorr = (TH1F *)hNum_sysUncorrLM->Clone(Form("h%sRatioLM_Uncorr", tag));

        int totalBins = hNum_statHM->GetNbinsX();
        for (int ibin = 1; ibin <= totalBins; ++ibin)
        {
            double numYieldHM = hNum_statHM->GetBinContent(ibin);
            double numStatErrHM = hNum_statHM->GetBinError(ibin);
            double numSysErrHM = hNum_sysHM->GetBinError(ibin);
            double numSysUncorrErrHM = hNum_sysUncorrHM->GetBinError(ibin);

            double numYieldLM = hNum_statLM->GetBinContent(ibin);
            double numStatErrLM = hNum_statLM->GetBinError(ibin);
            double numSysErrLM = hNum_sysLM->GetBinError(ibin);
            double numSysUncorrErrLM = hNum_sysUncorrLM->GetBinError(ibin);

            double xLow = hNum_statHM->GetBinLowEdge(ibin);
            double xHigh = xLow + hNum_statHM->GetBinWidth(ibin);

            double kaonYieldHM = getKaonYield(hKshort_statHM, fitFcn1, xLow, xHigh);
            double kaonYieldLM = getKaonYield(hKshort_statLM, fitFcn2, xLow, xHigh);

            if (numYieldHM <= 0 || kaonYieldHM <= 0)
            {
                out.hRatioHM_stat->SetBinContent(ibin, 0);
                out.hRatioHM_stat->SetBinError(ibin, 0);
                out.hRatioHM_sys->SetBinContent(ibin, 0);
                out.hRatioHM_sys->SetBinError(ibin, 0);
                out.hRatioHM_Uncorr->SetBinContent(ibin, 0);
                out.hRatioHM_Uncorr->SetBinError(ibin, 0);
            }
            else
            {
                double ratioHM = numYieldHM / kaonYieldHM;
                double kaonStatErrHM = getKaonErr(hKshort_statHM, xLow, xHigh);
                double kaonSysErrHM = getKaonErr(hKshort_sysHM, xLow, xHigh);
                double kaonSysUncorrErrHM = getKaonErr(hKshort_sysUncorrHM, xLow, xHigh);

                double ratioStatErrHM = ratioHM * std::hypot(numStatErrHM / numYieldHM, kaonStatErrHM / kaonYieldHM);
                double ratioSysErrHM = ratioHM * std::hypot(numSysErrHM / numYieldHM, kaonSysErrHM / kaonYieldHM);
                double ratioSysUncorrErrHM = ratioHM * std::hypot(numSysUncorrErrHM / numYieldHM, kaonSysUncorrErrHM / kaonYieldHM);

                out.hRatioHM_stat->SetBinContent(ibin, ratioHM);
                out.hRatioHM_stat->SetBinError(ibin, ratioStatErrHM);
                out.hRatioHM_sys->SetBinContent(ibin, ratioHM);
                out.hRatioHM_sys->SetBinError(ibin, ratioSysErrHM);
                out.hRatioHM_Uncorr->SetBinContent(ibin, ratioHM);
                out.hRatioHM_Uncorr->SetBinError(ibin, ratioSysUncorrErrHM);
            }

            if (numYieldLM <= 0 || kaonYieldLM <= 0)
            {
                out.hRatioLM_stat->SetBinContent(ibin, 0);
                out.hRatioLM_stat->SetBinError(ibin, 0);
                out.hRatioLM_sys->SetBinContent(ibin, 0);
                out.hRatioLM_sys->SetBinError(ibin, 0);
                out.hRatioLM_Uncorr->SetBinContent(ibin, 0);
                out.hRatioLM_Uncorr->SetBinError(ibin, 0);
            }
            else
            {
                double ratioLM = numYieldLM / kaonYieldLM;
                double kaonStatErrLM = getKaonErr(hKshort_statLM, xLow, xHigh);
                double kaonSysErrLM = getKaonErr(hKshort_sysLM, xLow, xHigh);
                double kaonSysUncorrErrLM = getKaonErr(hKshort_sysUncorrLM, xLow, xHigh);

                double ratioStatErrLM = ratioLM * std::hypot(numStatErrLM / numYieldLM, kaonStatErrLM / kaonYieldLM);
                double ratioSysErrLM = ratioLM * std::hypot(numSysErrLM / numYieldLM, kaonSysErrLM / kaonYieldLM);
                double ratioSysUncorrErrLM = ratioLM * std::hypot(numSysUncorrErrLM / numYieldLM, kaonSysUncorrErrLM / kaonYieldLM);

                out.hRatioLM_stat->SetBinContent(ibin, ratioLM);
                out.hRatioLM_stat->SetBinError(ibin, ratioStatErrLM);
                out.hRatioLM_sys->SetBinContent(ibin, ratioLM);
                out.hRatioLM_sys->SetBinError(ibin, ratioSysErrLM);
                out.hRatioLM_Uncorr->SetBinContent(ibin, ratioLM);
                out.hRatioLM_Uncorr->SetBinError(ibin, ratioSysUncorrErrLM);
            }
        }

        // Double ratio: High mult. / Low mult.
        out.hDoubleRatioStat = (TH1F *)out.hRatioHM_stat->Clone(Form("h%sDoubleRatioStat", tag));
        out.hDoubleRatioStat->Divide(out.hRatioLM_stat);

        out.hDoubleRatioSys = (TH1F *)out.hRatioHM_Uncorr->Clone(Form("h%sDoubleRatioSys", tag));
        out.hDoubleRatioSys->Divide(out.hRatioLM_Uncorr);

        // Significance of deviation from unity
        out.hSignificance = (TH1F *)out.hDoubleRatioStat->Clone(Form("h%sSignificance", tag));
        for (int i = 1; i <= out.hDoubleRatioStat->GetNbinsX(); ++i)
        {
            double ratio = out.hDoubleRatioStat->GetBinContent(i);
            double statErr = out.hDoubleRatioStat->GetBinError(i);
            double sysErr = out.hDoubleRatioSys->GetBinError(i);
            double totalErr = std::hypot(statErr, sysErr);

            double sig = (totalErr > 0.0 && ratio > 0.0) ? std::abs(ratio - 1.0) / totalErr : 0.0;
            out.hSignificance->SetBinContent(i, sig);
            out.hSignificance->SetBinError(i, 0.0);
        }

        return out;
    };

    RatioPanelData kstarData = computeRatios("KstarK0s",
                                             hKstar_statHM, hKstar_sysHM, hKstar_sysUncorrHM,
                                             hKstar_statLM, hKstar_sysLM, hKstar_sysUncorrLM);

    RatioPanelData phiData = computeRatios("PhiK0s",
                                           hPhi_statHM, hPhi_sysHM, hPhi_sysUncorrHM,
                                           hPhi_statLM, hPhi_sysLM, hPhi_sysUncorrLM);

    // Find maximum significance of Phi/K0s within its plotted pT range [0.5, 6.0]
    double maxPhiSig = 0.0;
    for (int i = 1; i <= phiData.hSignificance->GetNbinsX(); ++i)
    {
        double binCenter = phiData.hSignificance->GetBinCenter(i);
        if (binCenter >= 0.5 && binCenter <= 6.0)
        {
            double val = phiData.hSignificance->GetBinContent(i);
            if (val > maxPhiSig)
                maxPhiSig = val;
        }
    }
    cout << "Maximum Phi/K0s significance (0.5 - 6.0 GeV/c): " << maxPhiSig << endl;

    // ---------------------------------------------------------
    // Side-by-side seamless 3-panel canvas setup
    // ---------------------------------------------------------
    auto makeHorizontalColumn = [](TCanvas *parent, const char *name, const char *title,
                                   double xMin, double xMax, bool isLeft,
                                   TPad *&pad1, TPad *&pad2, TPad *&pad3,
                                   double &pad1Size, double &pad2Size, double &pad3Size)
    {
        parent->cd();
        TPad *colPad = new TPad(name, title, xMin, 0.0, xMax, 1.0);
        colPad->SetFillStyle(4000);
        colPad->SetFrameFillStyle(4000);
        colPad->SetMargin(0.0, 0.0, 0.0, 0.0);
        colPad->Draw();
        colPad->cd();

        pad1Size = 0.47;
        pad2Size = 0.21;
        pad3Size = 0.32;

        // Zero gap between left and right columns; outer margins hold the Y-axes
        double leftM = isLeft ? 0.19 : 0.005;
        double rightM = isLeft ? 0.005 : 0.19;

        pad1 = new TPad(Form("%s_p1", name), "", 0.0, pad2Size + pad3Size, 1.0, 1.0);
        pad2 = new TPad(Form("%s_p2", name), "", 0.0, pad3Size, 1.0, pad2Size + pad3Size);
        pad3 = new TPad(Form("%s_p3", name), "", 0.0, 0.0, 1.0, pad3Size);

        pad1->SetLeftMargin(leftM);
        pad2->SetLeftMargin(leftM);
        pad3->SetLeftMargin(leftM);

        pad1->SetRightMargin(rightM);
        pad2->SetRightMargin(rightM);
        pad3->SetRightMargin(rightM);

        pad1->SetTopMargin(0.08);
        pad2->SetTopMargin(0.001);
        pad3->SetTopMargin(0.00);

        pad1->SetBottomMargin(0.001);
        pad2->SetBottomMargin(0.00);
        pad3->SetBottomMargin(0.35);

        pad1->SetTickx(1);
        pad1->SetTicky(1);
        pad2->SetTickx(1);
        pad2->SetTicky(1);
        pad3->SetTickx(1);
        pad3->SetTicky(1);

        pad1->Draw();
        pad2->Draw();
        pad3->Draw();
    };

    auto drawRatioColumn = [&](TPad *pad1, TPad *pad2, TPad *pad3,
                               double pad1Size, double pad2Size, double pad3Size,
                               RatioPanelData &data,
                               const char *yTitleTop,
                               double yMinTop, double yMaxTop,
                               double yMinMid, double yMaxMid,
                               double yMinBot, double yMaxBot,
                               double xMin, double xMax,
                               bool rightAxis,
                               const PanelAnnotations &ann)
    {
        const char *peOpt = rightAxis ? "pe Y+" : "pe";
        const char *histOpt = rightAxis ? "HIST Y+" : "HIST";

        // ===================== PAD 1: Single Ratios =====================
        pad1->cd();
        SetHistStyle(data.hRatioHM_stat, kColorsMult[0], 1.0, 20, 1.35, 2, 1);
        data.hRatioHM_stat->GetYaxis()->SetTitle(yTitleTop);
        data.hRatioHM_stat->GetYaxis()->CenterTitle(false);
        data.hRatioHM_stat->GetXaxis()->SetTitle("#it{p}_{T} (GeV/#it{c})");
        data.hRatioHM_stat->GetYaxis()->SetTitleOffset((rightAxis ? 1.95 : 1.75) * pad1Size);
        data.hRatioHM_stat->GetYaxis()->SetTitleSize(0.042 / pad1Size);
        data.hRatioHM_stat->GetXaxis()->SetTitleSize(0.042 / pad1Size);
        data.hRatioHM_stat->GetYaxis()->SetLabelSize(0.040 / pad1Size);
        data.hRatioHM_stat->GetXaxis()->SetLabelSize(0.040 / pad1Size);
        data.hRatioHM_stat->GetXaxis()->SetTickLength(0.03);
        data.hRatioHM_stat->GetYaxis()->SetTickLength(0.02);
        data.hRatioHM_stat->GetYaxis()->SetRangeUser(yMinTop, yMaxTop);
        data.hRatioHM_stat->GetXaxis()->SetRangeUser(xMin, xMax);
        data.hRatioHM_stat->Draw(peOpt);

        SetHistStyle(data.hRatioHM_sys, kColorsMult[0], 1.0, 20, 1.35, 2, 1);
        data.hRatioHM_sys->SetFillStyle(0);
        data.hRatioHM_sys->Draw("e2 same");

        SetHistStyle(data.hRatioHM_Uncorr, kColorsMult[0], 0.35, 20, 1.35, 2, 1);
        data.hRatioHM_Uncorr->SetFillColorAlpha(kColorsMult[0], 0.35);
        data.hRatioHM_Uncorr->SetFillStyle(1001);
        // data.hRatioHM_Uncorr->Draw("e2 same");

        SetHistStyle(data.hRatioLM_stat, kColorsMult[9], 1.0, 21, 1.35, 2, 1);
        data.hRatioLM_stat->Draw("pe same");

        SetHistStyle(data.hRatioLM_sys, kColorsMult[9], 1.0, 21, 1.35, 2, 1);
        data.hRatioLM_sys->SetFillStyle(0);
        data.hRatioLM_sys->Draw("e2 same");

        SetHistStyle(data.hRatioLM_Uncorr, kColorsMult[9], 0.35, 21, 1.35, 2, 1);
        data.hRatioLM_Uncorr->SetFillStyle(1001);
        data.hRatioLM_Uncorr->SetFillColorAlpha(kColorsMult[9], 0.35);
        // data.hRatioLM_Uncorr->Draw("e2 same");

        TLatex lat;
        lat.SetNDC();
        lat.SetTextFont(42);

        if (ann.legendKind == 1)
        {
            lat.SetTextSize(0.075);
            lat.DrawLatex(ann.labelX, ann.labelY, "ALICE Preliminary");
            lat.SetTextSize(0.064);
            lat.DrawLatex(ann.labelX, ann.labelY - 0.085, "pp, #sqrt{#it{s}} = 13.6 TeV");
            lat.DrawLatex(ann.labelX, ann.labelY - 0.165, "|y| < 0.5");
        }
        else if (ann.legendKind == 2)
        {
            TLegend *leg = new TLegend(ann.legendX1, ann.legendY1, ann.legendX2, ann.legendY2);
            leg->SetBorderSize(0);
            leg->SetFillStyle(0);
            leg->SetTextFont(42);
            leg->SetTextSize(0.068);
            leg->AddEntry(data.hRatioHM_stat, "FT0M: 0-1%", "p");
            leg->AddEntry(data.hRatioLM_stat, "FT0M: 70-100%", "p");
            leg->Draw();

            TLatex lat2;
            lat2.SetNDC();
            lat2.SetTextFont(42);
            lat2.SetTextSize(0.055);
            lat2.DrawLatex(0.08, 0.07, "Uncertainties: stat. (bars), sys. (boxes), uncorr. (shaded)");
        }

        // ===================== PAD 2: Double Ratio =====================
        pad2->cd();
        SetHistStyle(data.hDoubleRatioStat, kGray + 2, 1.0, 20, 1.35, 2, 1);
        data.hDoubleRatioStat->GetYaxis()->SetTitle("#frac{High mult.}{Low mult.}");
        data.hDoubleRatioStat->GetYaxis()->CenterTitle(true);
        data.hDoubleRatioStat->GetXaxis()->SetTitle("#it{p}_{T} (GeV/#it{c})");
        data.hDoubleRatioStat->GetYaxis()->SetTitleOffset((rightAxis ? 2.25 : 2.25) * pad2Size);
        data.hDoubleRatioStat->GetYaxis()->SetTitleSize(0.036 / pad2Size);
        data.hDoubleRatioStat->GetXaxis()->SetTitleSize(0.042 / pad2Size);
        data.hDoubleRatioStat->GetYaxis()->SetLabelSize(0.040 / pad2Size);
        data.hDoubleRatioStat->GetXaxis()->SetLabelSize(0.040 / pad2Size);
        data.hDoubleRatioStat->GetXaxis()->SetTickLength(0.06);
        data.hDoubleRatioStat->GetYaxis()->SetTickLength(0.02);
        data.hDoubleRatioStat->GetYaxis()->SetNdivisions(505);
        data.hDoubleRatioStat->GetYaxis()->SetRangeUser(yMinMid, yMaxMid);
        data.hDoubleRatioStat->GetXaxis()->SetRangeUser(xMin, xMax);
        data.hDoubleRatioStat->Draw(peOpt);

        SetHistStyle(data.hDoubleRatioSys, kGray + 2, 1.0, 20, 1.35, 2, 1);
        data.hDoubleRatioSys->SetFillStyle(0);
        data.hDoubleRatioSys->Draw("e2 same");

        TLine *unityLine = new TLine(xMin, 1.0, xMax, 1.0);
        unityLine->SetLineColor(kBlack);
        unityLine->SetLineStyle(2);
        unityLine->SetLineWidth(2);
        unityLine->Draw();

        // ===================== PAD 3: Significance =====================
        pad3->cd();
        SetHistoQA(data.hSignificance);
        data.hSignificance->SetTitle("");
        data.hSignificance->SetLineColor(kGray + 2);
        data.hSignificance->SetLineWidth(2);
        data.hSignificance->GetYaxis()->SetTitle("n#sigma");
        data.hSignificance->GetXaxis()->SetTitle("#it{p}_{T} (GeV/#it{c})");
        data.hSignificance->GetXaxis()->CenterTitle(false);
        data.hSignificance->GetYaxis()->SetTitleSize(0.042 / pad3Size);
        data.hSignificance->GetYaxis()->SetLabelSize(0.125);
        data.hSignificance->GetXaxis()->SetTitleSize(0.125);
        data.hSignificance->GetXaxis()->SetLabelSize(0.125);
        data.hSignificance->GetXaxis()->SetTickLength(0.04);
        data.hSignificance->GetYaxis()->SetTickLength(0.03);
        data.hSignificance->GetXaxis()->SetRangeUser(xMin, xMax);
        data.hSignificance->GetYaxis()->SetTitleOffset((rightAxis ? 1.50 : 1.80) * pad3Size);
        data.hSignificance->GetYaxis()->SetNdivisions(505);
        data.hSignificance->GetYaxis()->SetRangeUser(yMinBot, yMaxBot);
        data.hSignificance->Draw(histOpt);

        TLine *maxPhiSigLine = new TLine(xMin, maxPhiSig, xMax, maxPhiSig);
        maxPhiSigLine->SetLineColor(kGray + 1);
        maxPhiSigLine->SetLineStyle(2);
        maxPhiSigLine->SetLineWidth(2);
        maxPhiSigLine->Draw("same");
    };

    // ---------------------------------------------------------
    // Create seamless side-by-side canvas
    // ---------------------------------------------------------
    TCanvas *cCombined = new TCanvas("cCombined", "K*0/K0s and Phi/K0s Differential Ratios", 1200, 750);
    cCombined->SetMargin(0.0, 0.0, 0.0, 0.0);
    cCombined->SetFillColor(0);
    cCombined->SetBorderMode(0);
    cCombined->SetFrameBorderMode(0);
    cCombined->cd();

    TPad *padKstar1, *padKstar2, *padKstar3;
    TPad *padPhi1, *padPhi2, *padPhi3;
    double kPad1Size, kPad2Size, kPad3Size;
    double pPad1Size, pPad2Size, pPad3Size;

    makeHorizontalColumn(cCombined, "colKstar", "K*0/K0s", 0.0, 0.50, true,
                         padKstar1, padKstar2, padKstar3, kPad1Size, kPad2Size, kPad3Size);
    makeHorizontalColumn(cCombined, "colPhi", "Phi/K0s", 0.50, 1.0, false,
                         padPhi1, padPhi2, padPhi3, pPad1Size, pPad2Size, pPad3Size);

    const PanelAnnotations kstarAnn{
        0.24, // labelX
        0.82, // labelY
        1,    // legendKind: 1 = ALICE + system text
        0.0, 0.0, 0.0, 0.0};

    const PanelAnnotations phiAnn{
        0.0,  // labelX
        0.0,  // labelY
        2,    // legendKind: 2 = multiplicity legend
        0.02, // legendX1 (shifted left since left margin is now 0.005)
        0.70, // legendY1
        0.35, // legendX2
        0.87  // legendY2
    };

    drawRatioColumn(padKstar1, padKstar2, padKstar3,
                    kPad1Size, kPad2Size, kPad3Size,
                    kstarData,
                    "K^{*0} / K^{0}_{S}",
                    0.08, 1.15, // Top panel Y range
                    0.35, 1.65, // Middle panel Y range
                    0.0, 12.5,  // Bottom panel Y range
                    0.0, 9.99,  // 9.99 prevents "10" label from colliding with "0.5" on the right plot
                    false,      // rightAxis = false (axes on left)
                    kstarAnn);

    drawRatioColumn(padPhi1, padPhi2, padPhi3,
                    pPad1Size, pPad2Size, pPad3Size,
                    phiData,
                    "#phi / K^{0}_{S}",
                    0.02, 0.45, // Top panel Y range
                    0.35, 1.65, // Middle panel Y range
                    0.0, 12.5,  // Bottom panel Y range
                    0.5, 6.0,   // Phi pT range
                    true,       // rightAxis = true (axes drawn on right with "Y+")
                    phiAnn);

    cCombined->Update();

    cCombined->SaveAs("../figures/KstarPhiK0spTDiffRatios.pdf");
}