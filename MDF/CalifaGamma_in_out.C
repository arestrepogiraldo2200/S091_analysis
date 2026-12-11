// // MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF
#include "MDF_s118_OPTIMIZED.h"
// // MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF

#include <fstream>
#include <algorithm>
#include <cmath>

#include "TH2D.h"
#include "TH1D.h"
#include "TSpectrum.h"
#include <vector>
#include <algorithm>

/////////////////////////////////////////////////////////////////////////////////////////
// Definitions of strings and histograms
char fname1[200], fname2[200], fname3[200], fname4[200], fname5[200], fname6[200], fname7[200], fname8[200], fname9[200], fname10[200], fname11[200], fname12[200], fname13[200], fname14[200], fname15[200], fname16[200], fname17[200], fname18[200], fname19[200], fname20[200], fname21[200], fname22[200], fname23[200], fname24[200], fname25[200], fname26[200], fname27[200];

int tpat;

// MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF

TString MDF_PoQ_file = "./MDF_params.txt";
// TString MDF_PoQ_file = "./MDF_params_path.txt";
// TString MDF_PoQ_file = "./MDF_PoQ_1456A_20240221.txt";

const TString isotopeTag = "CALIFA_MATT";
const TString incommingC = "12Cs";
const TString incommingCcurrent = "12Cs";

const TString outputRootDir = Form("%s_mdf", isotopeTag.Data());
const TString outputPngDir = Form("%s_mdf", isotopeTag.Data());
const TString detectorLabFile = Form("%s/%s_lab.root", outputRootDir.Data(), isotopeTag.Data());
const TString outputRootFile = Form("%s/%s_mdf.root", outputRootDir.Data(), isotopeTag.Data());
Double_t Actual_Current;     

// Constant beta. Calculated with lise++ from the Brho of FRS
// const double beta_b  = 0.6832911;   // 10C
// const double beta_b  = 0.7212162;   // 11C
const double beta_b  = 0.7409629;   // 12C
// const double beta_b  = 0.7813805;   // 13C
// const double beta_b  = 0.8052148;   // 14C
const double gamma_b = 1.0/std::sqrt(1.0-beta_b*beta_b);
const double factor_b  = 3.33555703802535; 
const double mu = 0.93149410372;

Double_t mdf_data[7]={0};

// MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF

double recalib_tofd_c0[4][44] = {{0.0}};
double recalib_tofd_c1[4][44] = {{0.0}};
double recalib_tofd_c2[4][44] = {{0.0}};

// Before GLAD
TH1D* h_LOS_X;
TH1D* h_MWPC1_X;

// After GLAD
TH1D* h_FI31_X;
TH1D* h_FI32_X;
TH1D* h_FI33_X;
TH1D* h_FICOMB_X;
TH1D* h_TOFD_X;

// Area histogram
TH1D* h_area;

// Hits per event histograms
TH1D* h_hits_LOS;
TH1D* h_hits_MWPC1;
TH1D* h_hits_FI31;
TH1D* h_hits_FI32;
TH1D* h_hits_FI33;
TH1D* h_hits_TOFD;
TH1D* h_hits_FRS;

// TOFD charge per plane
TH2F* bar_Eloss[4];
TH2F* bar_Eloss_rec[4];

// Correlation
TH2D* h_FI33_FI32_X;
TH2D* h_FI31_FI32_X;
TH2D* h_FI33_FI31_combined_FI32_X;

// P/Q histogram
TH1D* h_PoQ;
// A/Q histogram
TH1D* h_AoQ;

// ToF
TH1D* h_ToF;

// Correlated area
TH2D* h_FIB31_FIB33_combined_FIB32_area;

// Correlated Brho and beta
TH2D* h_Brho;
TH2D* h_Beta;

// Charge and momentum space
TH2D* h_PoQvsQ;
TH2D* h_AoQvsQ;
TH2D* h_AoQvsQ_cut;
TH2D* h_AoZvsZ_FRS;
TH2D* h_AoZvsZ_FRS_cut;

// Correlations between detectors before and after
TH2D* h_MWPC1_FI31_FI33_X_single_corr;
TH2D* h_MWPC1_FI32_X_single_corr;

vector<R3BLosHitData*> LOS_hit;
vector<R3BMwpcHitData*> MWPC1_hit;
vector<R3BFiberMAPMTHitData> FI32_corr_hit;
vector<R3BFiberMAPMTHitData> FI33_corr_hit;
vector<R3BFiberMAPMTHitData> FI31_corr_hit;

TH2D* h_Califa_Components;
TH1D* h_Califa_hits;
TH1D* h_Califa_Ns;
TH1D* h_Califa_Nf;
TH2D* h_Califa_Ns_Nf;
TH1D* h_Califa_CC;
TH1D* h_Califa_GAMMAS;

TH1D* h_CALIFAE;
TH2D* h_CALIFAECORR;
TH2D* h_CALIFATHETA;
TH1D* h_CALIFATHETASUM;
TH2D* h_CALIFAPHI;
TH2D* h_Califa_energy_theta;
TH2D* h_Califa_energy_theta_doppler;

// To cut in FRS
bool FRS_CUT;

// #############################################################################################################################
// Calculate the area of the triangle between hits in the fiber detectors
double TriangleArea(double x1, double y1, double x2, double y2,  double x3, double y3){
    return 0.5*std::abs((x1*(y2-y3) + x2*(y3-y1) + x3*(y1-y2)));
}

// #############################################################################################################################
// Loads recalibration parameters of TOFD
bool LoadCalibrationMatrix(const TString& fileName, double values[4][44]){
    std::ifstream input(fileName.Data());
    if (!input.is_open()) {
        std::cout << "Failed to open " << fileName << " for reading" << std::endl;
        return false;
    }

    for (int plane = 0; plane < 4; ++plane) {
        for (int bar = 0; bar < 44; ++bar) {
            if (!(input >> values[plane][bar])) {
                std::cout << "Failed to read " << fileName << " at row " << plane << " column " << bar << std::endl;
                return false;
            }
        }
    }

    std::cout << "Loaded " << fileName << std::endl;
    return true;
}

// #############################################################################################################################
// Displaces the center of the distribution in MWPC
double averageMWPC1(std::string filename){

    TChain chain("evt");
    
    chain.Add(filename.c_str());

    TClonesArray* hitMWPC1 = new TClonesArray("R3BMwpcHitData",5);
    chain.SetBranchAddress("Mwpc1HitData", &hitMWPC1);

    TClonesArray* hitLOS = new TClonesArray("R3BLosHitData",5);
    chain.SetBranchAddress("LosHit", &hitLOS);

    TClonesArray* hitFI31 = new TClonesArray("R3BFiberMAPMTHitData",5);
    chain.SetBranchAddress("Fi31Hit", &hitFI31);

    TClonesArray* hitFI32 = new TClonesArray("R3BFiberMAPMTHitData",5);
    chain.SetBranchAddress("Fi32Hit", &hitFI32);

    TClonesArray* hitFI33 = new TClonesArray("R3BFiberMAPMTHitData",5);
    chain.SetBranchAddress("Fi33Hit", &hitFI33);

    TClonesArray* hitTOFD = new TClonesArray("R3BTofdHitData",5);
    chain.SetBranchAddress("TofdHit", &hitTOFD);

    const Long64_t nevent = chain.GetEntries();
    double sumMWPC1 = 0.0;
    Long64_t nMWPC1Entries = 0;

    for (Long64_t e = 0; e < nevent; ++e) {

        hitMWPC1->Clear();
        hitLOS->Clear();
        hitFI31->Clear();
        hitFI32->Clear();
        hitFI33->Clear();
        hitTOFD->Clear();
        chain.GetEntry(e);

        const Long64_t LosHitPerEvent = hitLOS->GetEntriesFast();
        const Long64_t mwpc1Hits = hitMWPC1->GetEntriesFast();
        const Long64_t Fi31HitPerEvent = hitFI31->GetEntriesFast();
        const Long64_t Fi32HitPerEvent = hitFI32->GetEntriesFast();
        const Long64_t Fi33HitPerEvent = hitFI33->GetEntriesFast();
        const Long64_t TofdHitPerEvent = hitTOFD->GetEntriesFast();

        bool b_tofdq = false;
        for (Long64_t p = 0; p < TofdHitPerEvent; ++p) {
            auto* hitTofd = static_cast<R3BTofdHitData*>(hitTOFD->At(p));
            if (!hitTofd) {
                continue;
            }

            const double eloss = hitTofd->GetEloss();
            if (eloss > 5.5 && eloss < 6.5) {
                b_tofdq = true;
                break;
            }
        }

        if (!(TofdHitPerEvent == 4  && LosHitPerEvent == 1 && mwpc1Hits == 1 && Fi32HitPerEvent == 1 && (Fi31HitPerEvent == 1 || Fi33HitPerEvent == 1) && b_tofdq)) {
            continue;
        }

        for (Long64_t p = 0; p < mwpc1Hits; ++p) {
            auto* hit = static_cast<R3BMwpcHitData*>(hitMWPC1->At(p));
            if (!hit) {
                continue;
            }

            const double hitX = hit->GetX();
            if (!std::isfinite(hitX)) {
                continue;
            }

            sumMWPC1 += hitX;
            ++nMWPC1Entries;
        }
    }

    if (nMWPC1Entries == 0) {
        std::cout << "No valid MWPC1 hits found in file: " << filename << std::endl;
        return 0.0;
    }

    const double average = sumMWPC1 / static_cast<double>(nMWPC1Entries);
    std::cout << "Average MWPC1 X over " << nMWPC1Entries << " hits in " << filename << ": " << average << std::endl;

    return average;
}

// #############################################################################################################################
// Definition of the ellipse to perform mass cut
bool AoZ_vs_Z(double Z, double Z0, double AoZ, double AoZ0, double AoZ_semimajor, double Z_semimajor){

    bool inEllipse = (((Z - Z0) * (Z - Z0)) / (Z_semimajor * Z_semimajor) + ((AoZ - AoZ0) * (AoZ - AoZ0)) / (AoZ_semimajor * AoZ_semimajor) <= 1.0);
    return inEllipse;

}

// #############################################################################################################################                
// Fit of a 2d histogram ///////////////////////////////////////////////////////////////
struct Gaussian2DFitResult {
    bool ok = false;
    double amplitude = 0.0;
    double meanX = 0.0;
    double sigmaX = 0.0;
    double meanY = 0.0;
    double sigmaY = 0.0;
    double amplitudeErr = 0.0;
    double meanXErr = 0.0;
    double sigmaXErr = 0.0;
    double meanYErr = 0.0;
    double sigmaYErr = 0.0;
    double chi2 = 0.0;
    int ndf = 0;
};

// #############################################################################################################################
Gaussian2DFitResult FitGaussian2DInRegion(TH2D* hist,double xmin, double xmax, double ymin, double ymax){

    Gaussian2DFitResult result;

    if (!hist) {
        std::cout << "FitGaussian2DInRegion: null histogram" << std::endl;
        return result;
    }

    if (xmin >= xmax || ymin >= ymax) {
        std::cout << "FitGaussian2DInRegion: invalid region" << std::endl;
        return result;
    }

    int xbin1 = std::max(1, hist->GetXaxis()->FindFixBin(xmin));
    int xbin2 = std::min(hist->GetNbinsX(), hist->GetXaxis()->FindFixBin(xmax));
    int ybin1 = std::max(1, hist->GetYaxis()->FindFixBin(ymin));
    int ybin2 = std::min(hist->GetNbinsY(), hist->GetYaxis()->FindFixBin(ymax));

    double sumW = 0.0;
    double sumWX = 0.0;
    double sumWY = 0.0;
    double sumWXX = 0.0;
    double sumWYY = 0.0;
    double maxBinContent = 0.0;

    for (int ix = xbin1; ix <= xbin2; ++ix) {
        const double x = hist->GetXaxis()->GetBinCenter(ix);
        for (int iy = ybin1; iy <= ybin2; ++iy) {
            const double y = hist->GetYaxis()->GetBinCenter(iy);
            const double w = hist->GetBinContent(ix, iy);

            if (w <= 0.0) {
                continue;
            }

            sumW += w;
            sumWX += w * x;
            sumWY += w * y;
            sumWXX += w * x * x;
            sumWYY += w * y * y;
            if (w > maxBinContent) {
                maxBinContent = w;
            }
        }
    }

    if (sumW <= 0.0) {
        std::cout << "FitGaussian2DInRegion: no entries in requested region" << std::endl;
        return result;
    }

    const double meanX = sumWX / sumW;
    const double meanY = sumWY / sumW;
    const double varX = std::max(1e-12, sumWXX / sumW - meanX * meanX);
    const double varY = std::max(1e-12, sumWYY / sumW - meanY * meanY);
    const double sigmaX = std::sqrt(varX);
    const double sigmaY = std::sqrt(varY);

    TF2 gaus2d("gaus2d",
               "[0]*exp(-0.5*(((x-[1])/[2])*((x-[1])/[2]) + ((y-[3])/[4])*((y-[3])/[4])))",
               xmin, xmax, ymin, ymax);

    gaus2d.SetParNames("Amplitude", "MeanX", "SigmaX", "MeanY", "SigmaY");
    gaus2d.SetParameters(maxBinContent, meanX, sigmaX, meanY, sigmaY);
    gaus2d.SetParLimits(2, 1e-6, xmax - xmin);
    gaus2d.SetParLimits(4, 1e-6, ymax - ymin);

    TFitResultPtr fitResult = hist->Fit(&gaus2d, "RQ0S");

    if (fitResult.Get() && fitResult->IsValid()) {
        result.ok = true;
        result.amplitude = gaus2d.GetParameter(0);
        result.meanX = gaus2d.GetParameter(1);
        result.sigmaX = gaus2d.GetParameter(2);
        result.meanY = gaus2d.GetParameter(3);
        result.sigmaY = gaus2d.GetParameter(4);

        result.amplitudeErr = gaus2d.GetParError(0);
        result.meanXErr = gaus2d.GetParError(1);
        result.sigmaXErr = gaus2d.GetParError(2);
        result.meanYErr = gaus2d.GetParError(3);
        result.sigmaYErr = gaus2d.GetParError(4);

        result.chi2 = fitResult->Chi2();
        result.ndf = fitResult->Ndf();
    } else {
        std::cout << "FitGaussian2DInRegion: fit failed, returning initial estimates" << std::endl;
        result.amplitude = maxBinContent;
        result.meanX = meanX;
        result.sigmaX = sigmaX;
        result.meanY = meanY;
        result.sigmaY = sigmaY;
    }

    return result;
}

// #############################################################################################################################
void CalifaGamma_in_out(){

    // MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF
    MDF_PoQ = new R3BMDFWrapper(MDF_PoQ_file);
    // MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF

    /////////////////////////////////////////////////////////////////////////////////////////
    // Set histograms canvas and axis titles here

    int fiber_bins = 100; 
    int mwpc1_bins = 200; 

    // X-position histograms

    h_LOS_X = new TH1D("LOS x position","LOS x position",300,-3,2);
    h_LOS_X->GetXaxis()->SetTitle("LOS x position");

    h_MWPC1_X = new TH1D("MWPC1 x position","MWPC1 x position",mwpc1_bins,-150,0);
    h_MWPC1_X->GetXaxis()->SetTitle("MWPC1 x position");

    h_FI31_X = new TH1D("FI31 x position","FI31 x position",fiber_bins,-26.4,26.4);
    h_FI31_X->GetXaxis()->SetTitle("FI31 x position [cm]");

    h_FI32_X = new TH1D("FI32 x position","FI32 x position",fiber_bins,-26.4,26.4);
    h_FI32_X->GetXaxis()->SetTitle("FI32 x position [cm]");

    h_FI33_X = new TH1D("FI33 x position","FI33 x position",fiber_bins,-26.4,26.4);
    h_FI33_X->GetXaxis()->SetTitle("FI33 x position [cm]");

    h_FICOMB_X = new TH1D("FI31 & FI33 x position","FI31 & FI33 x position", 2*fiber_bins,-52.8, 52.8);
    h_FICOMB_X->GetXaxis()->SetTitle("FI31 & FI33 x position [cm]");

    h_TOFD_X = new TH1D("TOFD x position","TOFD x position",100,-60,60);
    h_TOFD_X->GetXaxis()->SetTitle("TOFD x position [cm]");

    // Hits histograms
    h_hits_LOS = new TH1D("Hits per event LOS", "Hits per event LOS",20, 0, 20);
    h_hits_LOS->GetXaxis()->SetTitle("Hits per event LOS");

    h_hits_MWPC1 = new TH1D("Hits per event MWPC1", "Hits per event MWPC1",20, 0, 20);
    h_hits_MWPC1->GetXaxis()->SetTitle("Hits per event MWPC1");

    h_hits_FI31 = new TH1D("Hits per event 31", "Hits per event 31",20, 0, 20);
    h_hits_FI31->GetXaxis()->SetTitle("Hits per event 31");

    h_hits_FI32 = new TH1D("Hits per event 32", "Hits per event 32",20, 0, 20);
    h_hits_FI32->GetXaxis()->SetTitle("Hits per event 32");

    h_hits_FI33 = new TH1D("Hits per event 33", "Hits per event 33",20, 0, 20);
    h_hits_FI33->GetXaxis()->SetTitle("Hits per event 33");

    h_hits_TOFD = new TH1D("Hits per event ToFD", "Hits per event ToFD",20, 0, 20);
    h_hits_TOFD->GetXaxis()->SetTitle("Hits per event ToFD");

    h_hits_FRS = new TH1D("Hits per event FRS", "Hits per event FRS",20, 0, 20);
    h_hits_FRS->GetXaxis()->SetTitle("Hits per event FRS");

    // Area histograms
    h_area = new TH1D("Area of hits in fibers","Area of hits in fibers", 100, 0, 500);
    h_area->GetXaxis()->SetTitle("Area of hits in fibers");

    /////////////////////////////////////////////////////////////////////////////////////////

    // Correlations in X-positions
    h_MWPC1_FI32_X_single_corr = new TH2D("X position MWPC1-FIB32 correlation single hit","X position MWPC1-FIB32 correlation single hit", mwpc1_bins,-150,0,fiber_bins,-26.4,26.4);
    h_MWPC1_FI32_X_single_corr->GetXaxis()->SetTitle("MWPC1 X-position");
    h_MWPC1_FI32_X_single_corr->GetYaxis()->SetTitle("FIB32 X-position [cm]");

    h_FI33_FI31_combined_FI32_X = new TH2D("X position FIB31&FIB33-FIB32 correlation","X position FIB31&FIB33-FIB32 correlation", fiber_bins, -26.4, 26.4, 300, -52.8, 52.8);
    h_FI33_FI31_combined_FI32_X->GetXaxis()->SetTitle("FIB32 X-position [cm]");
    h_FI33_FI31_combined_FI32_X->GetYaxis()->SetTitle("FIB31&FIB33 X-position [cm]");

    h_FIB31_FIB33_combined_FIB32_area = new TH2D("X position FIB31&FIB33-FIB32 combined correlation area","X position FIB31&FIB33-FIB32 combined correlation area", fiber_bins, -26.4, 26.4, 300, -52.8, 52.8);
    h_FIB31_FIB33_combined_FIB32_area->GetXaxis()->SetTitle("FIB32 X-position [cm]" );
    h_FIB31_FIB33_combined_FIB32_area->GetYaxis()->SetTitle("FIB31&FIB31 X-position [cm]");

    h_FI33_FI32_X = new TH2D("X position FIB33-FIB32 correlation area","X position FIB33-FIB32 correlation area", fiber_bins, -26.4, 26.4, 300, -52.8, 52.8);
    h_FI33_FI32_X->GetXaxis()->SetTitle("FIB32 X-position [cm]" );
    h_FI33_FI32_X->GetYaxis()->SetTitle("FIB33 X-position [cm]");

    h_FI31_FI32_X = new TH2D("X position FIB31-FIB32 correlation area","X position FIB31-FIB32 correlation area", fiber_bins, -26.4, 26.4, 300, -52.8, 52.8);
    h_FI31_FI32_X->GetXaxis()->SetTitle("FIB32 X-position [cm]" );
    h_FI31_FI32_X->GetYaxis()->SetTitle("FIB31 X-position [cm]");

    h_MWPC1_FI31_FI33_X_single_corr = new TH2D("X position MWPC1 and FIB31-FIB33 correlation single hit","X position MWPC1 and FIB31-FIB33 correlation single hit", mwpc1_bins, -150, 0, 300, -52.8, 52.8);
    h_MWPC1_FI31_FI33_X_single_corr->GetXaxis()->SetTitle("MWPC1 X-position [mm]" );
    h_MWPC1_FI31_FI33_X_single_corr->GetYaxis()->SetTitle("FIB31&FIB33 X-position [cm]");

    // Momentum P/Q
    h_PoQ = new TH1D("PoQ from MDF","PoQ from MDF", 5000, 0, 4);
    h_PoQ->GetXaxis()->SetTitle("PoQ [GeV/c]");

    h_PoQvsQ = new TH2D("Q vs P/Q from MDF","Q vs P/Q from MDF", 5000, 0, 4, 3000, 0, 8);
    h_PoQvsQ->GetXaxis()->SetTitle("PoQ [GeV/c]");
    h_PoQvsQ->GetYaxis()->SetTitle("Q");

    h_Brho = new TH2D("Brho FRS vs MDF","Brho FRS vs MDF", 3000, 6.4, 6.5, 3000, 5, 8);
    h_Brho->GetXaxis()->SetTitle("FRS Brho [Tm]");
    h_Brho->GetYaxis()->SetTitle("MDF Brho [Tm]");

    h_Beta = new TH2D("Beta FRS vs MDF","Beta FRS vs MDF", 3000, 0.72, 0.723, 3000, 5, 8);
    h_Beta->GetXaxis()->SetTitle("FRS Beta [Tm]");
    h_Beta->GetYaxis()->SetTitle("MDF Brho [Tm]");

    // Mass A/Q
    h_AoQ = new TH1D("AoQ from MDF","AoQ from MDF", 5000, 0, 4);
    h_AoQ->GetXaxis()->SetTitle("AoQ");

    h_AoQvsQ = new TH2D("Q vs A/Q from MDF", "Q vs A/Q from MDF", 5000, 0, 4, 3000, 0, 8);
    h_AoQvsQ->GetXaxis()->SetTitle("AoQ");
    h_AoQvsQ->GetYaxis()->SetTitle("Q");

    h_AoQvsQ_cut = new TH2D("Q vs A/Q from MDF cut", "Q vs A/Q from MDF cut", 5000, 0, 4, 3000, 0, 8);
    h_AoQvsQ_cut->GetXaxis()->SetTitle("AoQ");
    h_AoQvsQ_cut->GetYaxis()->SetTitle("Q");

    h_AoZvsZ_FRS = new TH2D("A/Q vs Q incomming","A/Q vs Q incomming", 5000, 0, 6, 3000, 0, 8);
    h_AoZvsZ_FRS->GetXaxis()->SetTitle("AoZ");
    h_AoZvsZ_FRS->GetYaxis()->SetTitle("Z");

    h_AoZvsZ_FRS_cut = new TH2D("A/Q vs Q incomming cut","A/Q vs Q incomming cut", 5000, 0, 6, 3000, 0, 8);
    h_AoZvsZ_FRS_cut->GetXaxis()->SetTitle("AoQ");
    h_AoZvsZ_FRS_cut->GetYaxis()->SetTitle("Q");

    // ToF
    h_ToF = new TH1D("Time of flight ToFD","Time of flight ToFD", 1000, 0, 1000);
    h_ToF->GetXaxis()->SetTitle("ToF (ns)");

    /////////////////////////////////////////////////////////////////////////////////////////
    // Califa 
    h_Califa_Components = new TH2D("Califa fast and slow components","Califa fast and slow components",5000,-50000,900000, 200,-0.5,1);
    h_Califa_Components->GetXaxis()->SetTitle("Nf+Ns");
    h_Califa_Components->GetYaxis()->SetTitle("Nf/(Nf+Ns)");

    h_Califa_hits = new TH1D("Hits per event CALIFA", "Hits per event CALIFA",20, 0, 20);
    h_Califa_hits->GetXaxis()->SetTitle("Hits per event CALIFA");

    h_Califa_Ns = new TH1D("CALIFA Ns", "CALIFA Ns",2000, -300000, 700000);
    h_Califa_Ns->GetXaxis()->SetTitle("Hits per event CALIFA");

    h_Califa_Nf = new TH1D("CALIFA Nf", "CALIFA Nf",2000, -100000, 400000);
    h_Califa_Nf->GetXaxis()->SetTitle("Hits per event CALIFA");

    h_Califa_Ns_Nf = new TH2D("Califa fast vs slow components","Califa fast vs slow components",2000, -300000, 700000, 2000, -100000, 400000);
    h_Califa_Ns_Nf->GetXaxis()->SetTitle("Nf");
    h_Califa_Ns_Nf->GetYaxis()->SetTitle("Ns");

    h_Califa_GAMMAS = new TH1D("Califa gamma rays","Califa gamma rays",1000, 0, 50000);
    h_Califa_GAMMAS->GetXaxis()->SetTitle("Energy");

    h_Califa_CC = new TH1D("Califa mother crystal","Califa mother crystal",2000, 1500, 6000);
    h_Califa_CC->GetXaxis()->SetTitle("Crystal ID");

    h_CALIFAE = new TH1D("Energy","Energy",100,0,700000);
    h_CALIFAE->GetXaxis()->SetTitle("Energy");

    h_CALIFATHETA = new TH2D("Angular correlation","Angular correlation",100,0,2,100,0,2);
    h_CALIFATHETA->GetXaxis()->SetTitle("Angle 1");
    h_CALIFATHETA->GetYaxis()->SetTitle("Angle 2");

    h_CALIFAPHI = new TH2D("Azimutal angular correlation","Azimutal angular correlation",100,-3.2,3.2,100,-3.2,3.2);
    h_CALIFAPHI->GetXaxis()->SetTitle("Angle 1");
    h_CALIFAPHI->GetYaxis()->SetTitle("Angle 2");

    h_CALIFAECORR = new TH2D("Energy correlations","Energy correlations",100,0,700000,100,0,700000);
    h_CALIFAECORR->GetXaxis()->SetTitle("Energy 1");
    h_CALIFAECORR->GetYaxis()->SetTitle("Energy 2");

    h_CALIFATHETASUM = new TH1D("Opening angle","Opening angle",100,0,2);
    h_CALIFATHETASUM->GetXaxis()->SetTitle("Opening angle");

    h_Califa_energy_theta = new TH2D("Theta angle vs energy","Theta angle vs energy",1000, 0, 3.1415, 1000,0, 50000);
    h_Califa_energy_theta->GetXaxis()->SetTitle("Theta");
    h_Califa_energy_theta->GetYaxis()->SetTitle("Energy");

    h_Califa_energy_theta_doppler = new TH2D("Theta angle vs energy Doppler corrected","Theta angle vs energy Doppler corrected",1000, 0, 3.1415, 1000,0, 50000);
    h_Califa_energy_theta_doppler->GetXaxis()->SetTitle("Theta");
    h_Califa_energy_theta_doppler->GetYaxis()->SetTitle("Energy");

    /////////////////////////////////////////////////////////////////////////////////////////
    // Loads the recalibration parameters

    if (incommingC.Contains("10C")) {
        LoadCalibrationMatrix("../ToFDcalibration/0300/quad_c0.txt", recalib_tofd_c0);
        LoadCalibrationMatrix("../ToFDcalibration/0300/quad_c1.txt", recalib_tofd_c1);
        LoadCalibrationMatrix("../ToFDcalibration/0300/quad_c2.txt", recalib_tofd_c2);
    }
    if (incommingC.Contains("11C")) {
        LoadCalibrationMatrix("../ToFDcalibration/0321/quad_c0.txt", recalib_tofd_c0);
        LoadCalibrationMatrix("../ToFDcalibration/0321/quad_c1.txt", recalib_tofd_c1);
        LoadCalibrationMatrix("../ToFDcalibration/0321/quad_c2.txt", recalib_tofd_c2);
    }
    if (incommingC.Contains("12Cp")) { 
        LoadCalibrationMatrix("../ToFDcalibration/180/quad_c0.txt", recalib_tofd_c0);
        LoadCalibrationMatrix("../ToFDcalibration/180/quad_c1.txt", recalib_tofd_c1);
        LoadCalibrationMatrix("../ToFDcalibration/180/quad_c2.txt", recalib_tofd_c2);         
    }
    if (incommingC.Contains("12Cs")) { 
        LoadCalibrationMatrix("../ToFDcalibration/0280/quad_c0.txt", recalib_tofd_c0);
        LoadCalibrationMatrix("../ToFDcalibration/0280/quad_c1.txt", recalib_tofd_c1);
        LoadCalibrationMatrix("../ToFDcalibration/0280/quad_c2.txt", recalib_tofd_c2);        
    }
    if (incommingC.Contains("13C")) {
        LoadCalibrationMatrix("../ToFDcalibration/0324/quad_c0.txt", recalib_tofd_c0);
        LoadCalibrationMatrix("../ToFDcalibration/0324/quad_c1.txt", recalib_tofd_c1);
        LoadCalibrationMatrix("../ToFDcalibration/0324/quad_c2.txt", recalib_tofd_c2);        
    }
    if (incommingC.Contains("14C")) { 
        LoadCalibrationMatrix("../ToFDcalibration/0260/quad_c0.txt", recalib_tofd_c0);
        LoadCalibrationMatrix("../ToFDcalibration/0260/quad_c1.txt", recalib_tofd_c1);
        LoadCalibrationMatrix("../ToFDcalibration/0260/quad_c2.txt", recalib_tofd_c2);        
    }
    if (incommingC.Contains("16C")) { 
        LoadCalibrationMatrix("./ToFDcalibration/0240/quad_c0.txt", recalib_tofd_c0);
        LoadCalibrationMatrix("./ToFDcalibration/0240/quad_c1.txt", recalib_tofd_c1);
        LoadCalibrationMatrix("./ToFDcalibration/0240/quad_c2.txt", recalib_tofd_c2);                               
    }

    if (incommingC.Contains("DEFAULT")) { 
        LoadCalibrationMatrix("./quad_c0.txt", recalib_tofd_c0);
        LoadCalibrationMatrix("./quad_c1.txt", recalib_tofd_c1);
        LoadCalibrationMatrix("./quad_c2.txt", recalib_tofd_c2);                               
    }

    // ToFD planes charges control
    int max_charge = 8;
    int nbins_Q = 2000;

    bar_Eloss[0] = new TH2F("Eloss plane 1", "Eloss plane 1", 44, 0, 45, nbins_Q, 0, max_charge);
    bar_Eloss[1] = new TH2F("Eloss plane 2", "Eloss plane 2", 44, 0, 45, nbins_Q, 0, max_charge);
    bar_Eloss[2] = new TH2F("Eloss plane 3", "Eloss plane 3", 44, 0, 45, nbins_Q, 0, max_charge);
    bar_Eloss[3] = new TH2F("Eloss plane 4", "Eloss plane 4", 44, 0, 45, nbins_Q, 0, max_charge);

    bar_Eloss_rec[0] = new TH2F("Eloss plane 1 recalibrated", "Eloss plane 1 recalibrated", 44, 0, 45, nbins_Q, 0, max_charge);
    bar_Eloss_rec[1] = new TH2F("Eloss plane 2 recalibrated", "Eloss plane 2 recalibrated", 44, 0, 45, nbins_Q, 0, max_charge);
    bar_Eloss_rec[2] = new TH2F("Eloss plane 3 recalibrated", "Eloss plane 3 recalibrated", 44, 0, 45, nbins_Q, 0, max_charge);
    bar_Eloss_rec[3] = new TH2F("Eloss plane 4 recalibrated", "Eloss plane 4 recalibrated", 44, 0, 45, nbins_Q, 0, max_charge);

    for(int a=0; a<4; a++) {
        bar_Eloss[a]->GetXaxis()->SetTitle("Bar ID");
        bar_Eloss[a]->GetYaxis()->SetTitle("Q"); 

        bar_Eloss_rec[a]->GetXaxis()->SetTitle("Bar ID");
        bar_Eloss_rec[a]->GetYaxis()->SetTitle("Q"); 
    }   

    /////////////////////////////////////////////////////////////////////////////////////////
    // Load the root file 

    TChain* chain = new TChain("evt"); 

    //sprintf(fname1,"./merged_MDF_runs.root"); 
    // sprintf(fname1,"./merged_MDF_runs_v3.root");
    // sprintf(fname1,"./main0280_0001_unpacked_NEW_TOFD.root");
    // sprintf(fname1,"./merged_MDF_runs_new.root"); 

    sprintf(fname1,"./main0284_0001_unpacked_025_final.root");
    // sprintf(fname1,"./main0284_0001_unpacked_los.root");

    // MDF runs
    // sprintf(fname1,"./main0326_0001_unpacked_MDF_v3.root");        // 10C
    // sprintf(fname1,"./main0321_0001_unpacked_MDF_v3.root");        // 11C
    // sprintf(fname1,"./main0327_0001_unpacked_MDF_v3.root");        // 12C
    // sprintf(fname1,"./main0324_0001_unpacked_MDF_v3.root");        // 13C
    // sprintf(fname1,"./main0325_0001_unpacked_MDF_v3.root");        // 14C

    // MDF runs FRS
    // sprintf(fname1,"./main0326_0001_unpacked_los.root");        // 10C
    // sprintf(fname1,"./main0321_0001_unpacked_los.root");        // 11C
    // sprintf(fname1,"./main0327_0001_unpacked_los.root");        // 12C
    // sprintf(fname1,"./main0324_0001_unpacked_los.root");        // 13C
    // sprintf(fname1,"./main0325_0001_unpacked_los.root");        // 14C
    // sprintf(fname1,"./merged_MDF_runs_new.root");               // All MDF carbons

    // 12C secondary
    // sprintf(fname1,"./main0274_0001_unpacked_los.root");
    // sprintf(fname2,"./main0275_0001_unpacked_los.root");
    // sprintf(fname3,"./main0276_0001_unpacked_los.root");
    // sprintf(fname4,"./main0277_0001_unpacked_los.root");
    // sprintf(fname5,"./main0278_0001_unpacked_los.root");
    // sprintf(fname6,"./main0279_0001_unpacked_los.root");
    // sprintf(fname7,"./main0280_0001_unpacked_los.root");
    // sprintf(fname8,"./main0281_0001_unpacked_los.root");
    // sprintf(fname9,"./main0282_0001_unpacked_los.root");
    // sprintf(fname10,"./main0283_0001_unpacked_los.root");
    // sprintf(fname11,"./main0284_0001_unpacked_los.root");
    // sprintf(fname12,"./main0285_0001_unpacked_los.root");
    // sprintf(fname13,"./main0286_0001_unpacked_los.root");

    // 12C primary beam
    // sprintf(fname1,"./main0173_0001_unpacked_los.root");
    // sprintf(fname2,"./main0174_0001_unpacked_los.root");
    // sprintf(fname3,"./main0175_0001_unpacked_los.root");
    // sprintf(fname4,"./main0176_0001_unpacked_los.root");
    // sprintf(fname5,"./main0177_0001_unpacked_los.root");
    // sprintf(fname6,"./main0178_0001_unpacked_los.root");
    // sprintf(fname7,"./main0179_0001_unpacked_los.root");
    // sprintf(fname8,"./main0180_0001_unpacked_los.root");
    // sprintf(fname9,"./main0181_0001_unpacked_los.root");
    // sprintf(fname10,"./main0182_0001_unpacked_los.root");
    // sprintf(fname11,"./main0183_0001_unpacked_los.root");
    // sprintf(fname12,"./main0184_0001_unpacked_los.root");
    // sprintf(fname13,"./main0185_0001_unpacked_los.root");
    // sprintf(fname14,"./main0186_0001_unpacked_los.root");
    // sprintf(fname15,"./main0187_0001_unpacked_los.root");
    // sprintf(fname16,"./main0188_0001_unpacked_los.root");
    // sprintf(fname17,"./main0189_0001_unpacked_los.root");
    // sprintf(fname18,"./main0190_0001_unpacked_los.root");
    // sprintf(fname19,"./main0191_0001_unpacked_los.root");
    // sprintf(fname20,"./main0192_0001_unpacked_los.root");
    // sprintf(fname21,"./main0193_0001_unpacked_los.root");
    // sprintf(fname22,"./main0194_0001_unpacked_los.root");

    // 10C beam
    // sprintf(fname1,"./main0197_0001_unpacked_los.root");
    // sprintf(fname2,"./main0198_0001_unpacked_los.root");
    // sprintf(fname3,"./main0199_0001_unpacked_los.root");
    // sprintf(fname4,"./main0200_0001_unpacked_los.root");
    // sprintf(fname5,"./main0201_0001_unpacked_los.root");
    // sprintf(fname6,"./main0202_0001_unpacked_los.root");
    // sprintf(fname7,"./main0203_0001_unpacked_los.root");
    // sprintf(fname8,"./main0204_0001_unpacked_los.root");
    // sprintf(fname9,"./main0205_0001_unpacked_los.root");
    // sprintf(fname10,"./main0206_0001_unpacked_los.root");
    // sprintf(fname11,"./main0207_0001_unpacked_los.root");
    // sprintf(fname12,"./main0208_0001_unpacked_los.root");
    // sprintf(fname13,"./main0209_0001_unpacked_los.root");
    // sprintf(fname14,"./main0210_0001_unpacked_los.root");
    // sprintf(fname15,"./main0211_0001_unpacked_los.root");
    // sprintf(fname16,"./main0212_0001_unpacked_los.root");
    // sprintf(fname17,"./main0213_0001_unpacked_los.root");
    // sprintf(fname18,"./main0214_0001_unpacked_los.root");
    // sprintf(fname19,"./main0215_0001_unpacked_los.root");
    // sprintf(fname20,"./main0216_0001_unpacked_los.root");
    // sprintf(fname21,"./main0217_0001_unpacked_los.root");
    // sprintf(fname22,"./main0218_0001_unpacked_los.root");
    // sprintf(fname23,"./main0219_0001_unpacked_los.root");
    // sprintf(fname24,"./main0220_0001_unpacked_los.root");
    // sprintf(fname25,"./main0221_0001_unpacked_los.root");
    // sprintf(fname26,"./main0222_0001_unpacked_los.root");
    // sprintf(fname27,"./main0223_0001_unpacked_los.root");

    // 14C beam
    // sprintf(fname1,"./main0253_0001_unpacked_los.root");
    // sprintf(fname2,"./main0254_0001_unpacked_los.root");
    // sprintf(fname3,"./main0255_0001_unpacked_los.root");
    // sprintf(fname4,"./main0256_0001_unpacked_los.root");
    // sprintf(fname5,"./main0257_0001_unpacked_los.root");
    // sprintf(fname6,"./main0258_0001_unpacked_los.root");
    // sprintf(fname7,"./main0259_0001_unpacked_los.root");
    // sprintf(fname8,"./main0260_0001_unpacked_los.root");
    // sprintf(fname9,"./main0261_0001_unpacked_los.root");
    // sprintf(fname10,"./main0262_0001_unpacked_los.root");
    // sprintf(fname11,"./main0263_0001_unpacked_los.root");
    // sprintf(fname12,"./main0264_0001_unpacked_los.root");
    // sprintf(fname13,"./main0265_0001_unpacked_los.root");
    // sprintf(fname14,"./main0266_0001_unpacked_los.root");
    // sprintf(fname15,"./main0267_0001_unpacked_los.root");
    // sprintf(fname16,"./main0268_0001_unpacked_los.root");
    // sprintf(fname17,"./main0269_0001_unpacked_los.root");
    // sprintf(fname18,"./main0270_0001_unpacked_los.root");
    // sprintf(fname19,"./main0271_0001_unpacked_los.root");

    // 16C beam
    // sprintf(fname1,"./main0231_0001_unpacked_los.root");
    // sprintf(fname2,"./main0232_0001_unpacked_los.root");
    // sprintf(fname3,"./main0233_0001_unpacked_los.root");
    // sprintf(fname4,"./main0234_0001_unpacked_los.root");
    // sprintf(fname5,"./main0235_0001_unpacked_los.root");
    // sprintf(fname6,"./main0236_0001_unpacked_los.root");
    // sprintf(fname7,"./main0237_0001_unpacked_los.root");
    // sprintf(fname8,"./main0238_0001_unpacked_los.root");
    // sprintf(fname9,"./main0239_0001_unpacked_los.root");
    // sprintf(fname10,"./main0240_0001_unpacked_los.root");
    // sprintf(fname11,"./main0241_0001_unpacked_los.root");
    // sprintf(fname12,"./main0242_0001_unpacked_los.root");
    // sprintf(fname13,"./main0243_0001_unpacked_los.root");
    // sprintf(fname14,"./main0244_0001_unpacked_los.root");
    // sprintf(fname15,"./main0245_0001_unpacked_los.root");
    // sprintf(fname16,"./main0246_0001_unpacked_los.root");
    // sprintf(fname17,"./main0247_0001_unpacked_los.root");
    // sprintf(fname18,"./main0248_0001_unpacked_los.root");
    // sprintf(fname19,"./main0249_0001_unpacked_los.root");
    // sprintf(fname20,"./main0250_0001_unpacked_los.root");
    // sprintf(fname21,"./main0251_0001_unpacked_los.root");
    // sprintf(fname22,"./main0252_0001_unpacked_los.root");

    // sprintf(fname1,"./main0202_0001_unpacked_los.root"); //10C
    // sprintf(fname1,"./main0260_0001_unpacked_los.root"); //14C
    // sprintf(fname1,"./main0240_0001_unpacked_los.root"); //16C

    // Cut in FRS incomming beam
    FRS_CUT = true;

    chain->Reset();
    chain->Add(fname1); 
    // chain->Add(fname2); 
    // chain->Add(fname3); 
    // chain->Add(fname4); 
    // chain->Add(fname5); 
    // chain->Add(fname6); 
    // chain->Add(fname7); 
    // chain->Add(fname8); 
    // chain->Add(fname9); 
    // chain->Add(fname10); 
    // chain->Add(fname11); 
    // chain->Add(fname12); 
    // chain->Add(fname13); 
    // chain->Add(fname14); 
    // chain->Add(fname15); 
    // chain->Add(fname16); 
    // chain->Add(fname17); 
    // chain->Add(fname18); 
    // chain->Add(fname19); 
    // chain->Add(fname20); 
    // chain->Add(fname21); 
    // chain->Add(fname22); 
    // chain->Add(fname23); 
    // chain->Add(fname24); 
    // chain->Add(fname25); 
    // chain->Add(fname26); 
    // chain->Add(fname27); 

    double MWPC_avrg, MWPC_avrg1, MWPC_avrg2, MWPC_avrg3, MWPC_avrg4, MWPC_avrg5, MWPC_avrg6, MWPC_avrg7, MWPC_avrg8, MWPC_avrg9, MWPC_avrg10, MWPC_avrg11, MWPC_avrg12, MWPC_avrg13, MWPC_avrg14, MWPC_avrg15, MWPC_avrg16, MWPC_avrg17, MWPC_avrg18, MWPC_avrg19, MWPC_avrg20, MWPC_avrg21, MWPC_avrg22, MWPC_avrg23, MWPC_avrg24, MWPC_avrg25, MWPC_avrg26, MWPC_avrg27;
    
    MWPC_avrg1 = averageMWPC1(fname1);
    // MWPC_avrg2 = averageMWPC1(fname2);
    // MWPC_avrg3 = averageMWPC1(fname3);
    // MWPC_avrg4 = averageMWPC1(fname4);
    // MWPC_avrg5 = averageMWPC1(fname5);
    // MWPC_avrg6 = averageMWPC1(fname6);
    // MWPC_avrg7 = averageMWPC1(fname7);
    // MWPC_avrg8 = averageMWPC1(fname8);
    // MWPC_avrg9 = averageMWPC1(fname9);
    // MWPC_avrg10 = averageMWPC1(fname10);
    // MWPC_avrg11 = averageMWPC1(fname11);
    // MWPC_avrg12 = averageMWPC1(fname12);
    // MWPC_avrg13 = averageMWPC1(fname13);
    // MWPC_avrg14 = averageMWPC1(fname14);
    // MWPC_avrg15 = averageMWPC1(fname15);
    // MWPC_avrg16 = averageMWPC1(fname16);
    // MWPC_avrg17 = averageMWPC1(fname17);
    // MWPC_avrg18 = averageMWPC1(fname18);
    // MWPC_avrg19 = averageMWPC1(fname19);
    // MWPC_avrg20 = averageMWPC1(fname20);
    // MWPC_avrg21 = averageMWPC1(fname21);
    // MWPC_avrg22 = averageMWPC1(fname22);
    // MWPC_avrg23 = averageMWPC1(fname23);
    // MWPC_avrg24 = averageMWPC1(fname24);
    // MWPC_avrg25 = averageMWPC1(fname25);
    // MWPC_avrg26 = averageMWPC1(fname26);
    // MWPC_avrg27 = averageMWPC1(fname27);

    MWPC_avrg = MWPC_avrg1;
    // MWPC_avrg = (MWPC_avrg1 + MWPC_avrg2 + MWPC_avrg3 + MWPC_avrg4 + MWPC_avrg5 + MWPC_avrg6 + MWPC_avrg7 + MWPC_avrg8 + MWPC_avrg9 + MWPC_avrg10 + MWPC_avrg11 + MWPC_avrg12 + MWPC_avrg13)/13;
    // MWPC_avrg = (MWPC_avrg1 + MWPC_avrg2 + MWPC_avrg3 + MWPC_avrg4 + MWPC_avrg5 + MWPC_avrg6 + MWPC_avrg7 + MWPC_avrg8 + MWPC_avrg9 + MWPC_avrg10 + MWPC_avrg11 + MWPC_avrg12 + MWPC_avrg13 + MWPC_avrg14 + MWPC_avrg15 +  MWPC_avrg16 + MWPC_avrg17 + MWPC_avrg18 + MWPC_avrg19 + MWPC_avrg20 + MWPC_avrg21 + MWPC_avrg22)/22;
    // MWPC_avrg = (MWPC_avrg1 + MWPC_avrg2 + MWPC_avrg3 + MWPC_avrg4 + MWPC_avrg5 + MWPC_avrg6 + MWPC_avrg7 + MWPC_avrg8 + MWPC_avrg9 + MWPC_avrg10 + MWPC_avrg11)/11;
    // MWPC_avrg = (MWPC_avrg1 + MWPC_avrg2 + MWPC_avrg3 + MWPC_avrg4 + MWPC_avrg5 + MWPC_avrg6 + MWPC_avrg7 + MWPC_avrg8 + MWPC_avrg9 + MWPC_avrg10 + MWPC_avrg11 + MWPC_avrg12 + MWPC_avrg13 + MWPC_avrg14 + MWPC_avrg15 +  MWPC_avrg16 + MWPC_avrg17 + MWPC_avrg18 + MWPC_avrg19)/19;
    // MWPC_avrg = (MWPC_avrg1 + MWPC_avrg2 + MWPC_avrg3 + MWPC_avrg4 + MWPC_avrg5 + MWPC_avrg6 + MWPC_avrg7 + MWPC_avrg8 + MWPC_avrg9 + MWPC_avrg10 + MWPC_avrg11 + MWPC_avrg12 + MWPC_avrg13 + MWPC_avrg14 + MWPC_avrg15 +  MWPC_avrg16 + MWPC_avrg17 + MWPC_avrg18 + MWPC_avrg19 + MWPC_avrg20 + MWPC_avrg21 + MWPC_avrg22 + MWPC_avrg23 + MWPC_avrg24 + MWPC_avrg25 + MWPC_avrg26 + MWPC_avrg27)/27;
    // MWPC_avrg = (MWPC_avrg1 + MWPC_avrg2 + MWPC_avrg3 + MWPC_avrg4 + MWPC_avrg5)/5;
    // MWPC_avrg = (MWPC_avrg9 + MWPC_avrg10 + MWPC_avrg11 + MWPC_avrg12 + MWPC_avrg13 + MWPC_avrg14 + MWPC_avrg15 +  MWPC_avrg16 + MWPC_avrg17 + MWPC_avrg18 + MWPC_avrg19 + MWPC_avrg20 + MWPC_avrg21 + MWPC_avrg22)/14;
    // MWPC_avrg = (MWPC_avrg1 + MWPC_avrg2 + MWPC_avrg3 )/3;

    // Load the branches with data as TClonesArrays 
	R3BEventHeader* header = new R3BEventHeader;    
    chain->SetBranchAddress("EventHeader.", &header);


    TClonesArray*  hitLOS = new TClonesArray("R3BLosHitData",5); 
	R3BLosHitData** hitLos;            
    chain->SetBranchAddress("LosHit", &hitLOS);                        
	Long64_t LosHitPerEvent = 0;  


    TClonesArray* hitMWPC1 = new TClonesArray("R3BMwpcHitData",5);
    R3BMwpcHitData** hitMwpc1;
    chain->SetBranchAddress("Mwpc1HitData", &hitMWPC1);
    Long64_t Mwpc1HitPerEvent = 0;  	


    TClonesArray* hitFI31 = new TClonesArray("R3BFiberMAPMTHitData",5);
	R3BFiberMAPMTHitData** hitFi31;
    chain->SetBranchAddress("Fi31Hit", &hitFI31);
	Long64_t Fi31HitPerEvent = 0;  	


    TClonesArray* hitFI32 = new TClonesArray("R3BFiberMAPMTHitData",5);
	R3BFiberMAPMTHitData** hitFi32;
    chain->SetBranchAddress("Fi32Hit", &hitFI32);
	Long64_t Fi32HitPerEvent = 0;  	


    TClonesArray* hitFI33 = new TClonesArray("R3BFiberMAPMTHitData",5);
	R3BFiberMAPMTHitData** hitFi33;
    chain->SetBranchAddress("Fi33Hit", &hitFI33);
	Long64_t Fi33HitPerEvent = 0;  	


	TClonesArray* hitTOFD = new TClonesArray("R3BTofdHitData",5);
	R3BTofdHitData** hitTofd;
	chain->SetBranchAddress("TofdHit", &hitTOFD);
	Long64_t TofdHitPerEvent = 0;  	


    TClonesArray* hitCALIFA = new TClonesArray("R3BCalifaClusterData",5);
	R3BCalifaClusterData** clusterCalifa;
	chain->SetBranchAddress("CalifaClusterData", &hitCALIFA);
	Long64_t CalifaHitPerEvent = 0;  


    TClonesArray* hitFRS = nullptr;
    R3BFrsData** hitFrs;
    Long64_t FrsHitPerEvent;

    if (FRS_CUT){
        hitFRS = new TClonesArray("R3BFrsData",5);
        chain->SetBranchAddress("FrsData", &hitFRS);
        FrsHitPerEvent = 0;
    }

    /////////////////////////////////////////////////////////////////////////////////////////
    // Struct to store the hits in the lab frame
    struct DetectorPosition {
        Double_t x;
        Double_t z;
    };

    DetectorPosition mwpc1{};
    DetectorPosition fib32{};
    DetectorPosition fib3133{};

    gSystem->mkdir(outputRootDir, kTRUE);
    TFile* detectorFile = new TFile(detectorLabFile, "RECREATE");
    detectorFile->cd();

    TTree* detectorTree = new TTree("detectors", "Detector x and z positions in lab frame");
    detectorTree->Branch("MWPC1", &mwpc1, "x/D:z/D");
    detectorTree->Branch("Fib32", &fib32, "x/D:z/D");
    detectorTree->Branch("Fib31_Fib33", &fib3133, "x/D:z/D");

    /////////////////////////////////////////////////////////////////////////////////////////

	Long64_t nevent = chain->GetEntries();
	cout << "Number of events in the tree: " << nevent << endl;

    int good_events = 0;
    int collinear = 0, noncollinear = 0;
    int evts1 = 0;
    int evts2 = 0;
    int evts3 = 0;
    int evts4 = 0;
    int evts5 = 0;

    // Constants for the transformation between reference frames of FIB32 and FIB31&33
    double FIB33frame_to_FIB32frame = 24.78;   //+26.4-2.0+1;
    double FIB31frame_to_FIB32frame = -26.9;   //-26.4+2.0-2.6;

    // Cut on Z and A/Z
    double Z0_plot; 
    double AoZ0_plot; 
    double AoZ_semimajor_plot;
    double Z_semimajor_plot; 

    // FRS values
    double FRSBeta;
    double FRSBrho;
    double FRSgamma;

        // Currents of GLAD
    if (incommingCcurrent== "10C") {
        Actual_Current = 1150;
        cout << "Secondary beam of " << incommingCcurrent << ". GLAD current: " << Actual_Current << endl;
    }
    else if (incommingCcurrent== "12Cp") { 
        Actual_Current = 1456;
        cout << "Primarty beam of " << incommingCcurrent << ". GLAD current: " << Actual_Current << endl;
    }
    else if (incommingCcurrent== "12Cs") { 
        Actual_Current = 1456;
        cout << "Secondary beam of " << incommingCcurrent << ". GLAD current: " << Actual_Current << endl;
    }
    else if (incommingCcurrent== "14C") { 
        Actual_Current = 1680;
        cout << "Secondary beam of " << incommingCcurrent << ". GLAD current: " << Actual_Current << endl;
    }
    else if (incommingCcurrent== "16C") { 
        Actual_Current = 1960;
        cout << "Secondary beam of " << incommingCcurrent << ". GLAD current: " << Actual_Current << endl;
    }
    else if (incommingCcurrent== "MDF") { 
        Actual_Current = 1490;
        cout << "Secondary beam of " << incommingCcurrent << ". GLAD current: " << Actual_Current << endl;
    }

    // Arrays to store the high energy and gamma hits
    R3BCalifaClusterData** clusterCalifaHIGH;
	R3BCalifaClusterData** clusterCalifaGAMMA;

	for(Long64_t e=0; e < nevent; e++){

        // Cleaning the vectors 
        hitLOS->Clear();
        hitMWPC1->Clear();
        hitFI31->Clear();
        hitFI32->Clear();
        hitFI33->Clear();
        hitTOFD->Clear();
        hitCALIFA->Clear();
        if (FRS_CUT){
            hitFRS->Clear();
        }

        chain->GetEvent(e);

        LOS_hit.clear();
        MWPC1_hit.clear();
        FI32_corr_hit.clear();
        FI33_corr_hit.clear();
        FI31_corr_hit.clear();

        // MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF
        mdf_tracks.clear();
        // MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF

        tpat              = header->GetTpat();
        LosHitPerEvent    = hitLOS->GetEntriesFast();
        Mwpc1HitPerEvent  = hitMWPC1->GetEntriesFast();
        Fi31HitPerEvent   = hitFI31->GetEntriesFast();
        Fi32HitPerEvent   = hitFI32->GetEntriesFast();
        Fi33HitPerEvent   = hitFI33->GetEntriesFast();
        TofdHitPerEvent   = hitTOFD->GetEntriesFast();
        CalifaHitPerEvent = hitCALIFA->GetEntriesFast();
        if (FRS_CUT){
            FrsHitPerEvent    = hitFRS->GetEntriesFast();
        }

        h_hits_LOS->Fill(LosHitPerEvent);
        h_hits_MWPC1->Fill(Mwpc1HitPerEvent);
        h_hits_FI31->Fill(Fi31HitPerEvent);
        h_hits_FI32->Fill(Fi32HitPerEvent);
        h_hits_FI33->Fill(Fi33HitPerEvent);
        h_hits_TOFD->Fill(TofdHitPerEvent);
        if (FRS_CUT){
            h_hits_FRS->Fill(FrsHitPerEvent);
        }

        if (Fi32HitPerEvent == 1 && Fi31HitPerEvent == 1 && Fi33HitPerEvent == 1 ){ evts1++; }
        if (Mwpc1HitPerEvent == 1 && Fi32HitPerEvent == 1 && Fi31HitPerEvent == 1 && Fi33HitPerEvent == 1 ){ evts2++; }
        if (LosHitPerEvent  == 1 && Mwpc1HitPerEvent == 1 && Fi32HitPerEvent == 1 && Fi31HitPerEvent == 1 && Fi33HitPerEvent == 1 ){ evts3++; }
        if (TofdHitPerEvent == 1 && LosHitPerEvent  == 1 && Mwpc1HitPerEvent == 1 && Fi32HitPerEvent == 1 && Fi31HitPerEvent == 1 && Fi33HitPerEvent == 1 ){ evts4++; }
        if ((TofdHitPerEvent == 4 || TofdHitPerEvent == 5) && LosHitPerEvent  == 1 && Mwpc1HitPerEvent == 1 && Fi32HitPerEvent == 1 && (Fi31HitPerEvent == 1 || Fi33HitPerEvent == 1) ){ evts5++; }

        // MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF
        SetMDFOffsets();
        // MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF

        /////////////////////////////////////////////////////////////////////////////////////////
        // if ((TofdHitPerEvent == 4 || TofdHitPerEvent == 5) && LosHitPerEvent  == 1 && Mwpc1HitPerEvent == 1 && Fi32HitPerEvent == 1 && (Fi31HitPerEvent == 1 || Fi33HitPerEvent == 1) ){
        // if (TofdHitPerEvent == 4 && LosHitPerEvent  == 1 && Mwpc1HitPerEvent == 1 && Fi32HitPerEvent == 1 && (Fi31HitPerEvent == 1 || Fi33HitPerEvent == 1) ){
        // if (CalifaHitPerEvent == 3 && FrsHitPerEvent == 1 && TofdHitPerEvent == 4 && LosHitPerEvent  == 1 && Mwpc1HitPerEvent == 1 && Fi32HitPerEvent == 1 && (Fi31HitPerEvent == 1 || Fi33HitPerEvent == 1) ){
        
        if (FrsHitPerEvent == 1 && TofdHitPerEvent == 4 && LosHitPerEvent  == 1 && Mwpc1HitPerEvent == 1 && Fi32HitPerEvent == 1 && (Fi31HitPerEvent == 1 || Fi33HitPerEvent == 1) ){

            /////////////////////////////////////////////////////////////////////////////////////////
            // Incomming PID
            bool b_AoZ_vs_Z;

            if (FRS_CUT){

                hitFrs = new R3BFrsData*[FrsHitPerEvent];
                b_AoZ_vs_Z = false;

                for(int p = 0; p < FrsHitPerEvent; p++){

                    hitFrs[p] = (R3BFrsData*)hitFRS->At(p);
                    double AoZ = hitFrs[p]->GetAq();                      
                    double Z   = hitFrs[p]->GetZ();   
                    FRSBeta   = hitFrs[p]->GetBeta();   
                    FRSBrho   = hitFrs[p]->GetBrho(); 
                    FRSgamma  = 1.0/std::sqrt(1.0-FRSBeta*FRSBeta);  

                    h_AoZvsZ_FRS->Fill(AoZ, Z);

                    double Z0; 
                    double AoZ0; 
                    double AoZ_semimajor;
                    double Z_semimajor; 

                    if (incommingC.Contains("10C")) {
                        Z0   = 5.99124; 
                        AoZ0 = 1.6704; 
                        AoZ_semimajor = 3*0.00333818;
                        Z_semimajor = 3*0.115022;

                        b_AoZ_vs_Z = AoZ_vs_Z(Z, Z0, AoZ, AoZ0, AoZ_semimajor, Z_semimajor);
                        if (b_AoZ_vs_Z == true){
                            h_AoZvsZ_FRS_cut->Fill(AoZ, Z);
                            break;
                        }  
                    }
                    if (incommingC.Contains("11C")) {
                        Z0   = 5.93806; 
                        AoZ0 = 1.83624; 
                        AoZ_semimajor = 3*0.000769833;
                        Z_semimajor = 3*0.104923;

                        b_AoZ_vs_Z = AoZ_vs_Z(Z, Z0, AoZ, AoZ0, AoZ_semimajor, Z_semimajor);
                        if (b_AoZ_vs_Z == true){
                            h_AoZvsZ_FRS_cut->Fill(AoZ, Z);
                            break;
                        }  
                    }
                    if (incommingC.Contains("12Cp")) { 
                        Z0   = 5.9343; 
                        AoZ0 = 2.00072; 
                        AoZ_semimajor = 3*0.00125541;
                        Z_semimajor = 3*0.107835; 

                        b_AoZ_vs_Z = AoZ_vs_Z(Z, Z0, AoZ, AoZ0, AoZ_semimajor, Z_semimajor);
                        if (b_AoZ_vs_Z == true){
                            h_AoZvsZ_FRS_cut->Fill(AoZ, Z);
                            break;
                        }  
                    }
                    if (incommingC.Contains("12Cs")) { 
                        Z0   = 5.9343; 
                        AoZ0 = 2.00072; 
                        AoZ_semimajor = 3*0.00125541;
                        Z_semimajor = 3*0.107835; 

                        b_AoZ_vs_Z = AoZ_vs_Z(Z, Z0, AoZ, AoZ0, AoZ_semimajor, Z_semimajor);
                        if (b_AoZ_vs_Z == true){
                            h_AoZvsZ_FRS_cut->Fill(AoZ, Z);
                            break;
                        }  
                    }
                    if (incommingC.Contains("13C")) {
                        Z0   = 5.89309; 
                        AoZ0 = 2.16951; 
                        AoZ_semimajor = 3*0.000774407;
                        Z_semimajor = 3*0.104414;

                        b_AoZ_vs_Z = AoZ_vs_Z(Z, Z0, AoZ, AoZ0, AoZ_semimajor, Z_semimajor);
                        if (b_AoZ_vs_Z == true){
                            h_AoZvsZ_FRS_cut->Fill(AoZ, Z);
                            break;
                        }  
                    }
                    if (incommingC.Contains("14C")) { 
                        Z0   = 6.00078; 
                        AoZ0 = 2.34058; 
                        AoZ_semimajor = 3*0.00108077;
                        Z_semimajor = 3*0.108631; 

                        b_AoZ_vs_Z = AoZ_vs_Z(Z, Z0, AoZ, AoZ0, AoZ_semimajor, Z_semimajor);
                        if (b_AoZ_vs_Z == true){
                            h_AoZvsZ_FRS_cut->Fill(AoZ, Z);
                            break;
                        }  
                    }
                    if (incommingC.Contains("16C")) { 
                        Z0   = 5.94488; 
                        AoZ0 = 2.66887; 
                        AoZ_semimajor = 3*0.00166178;
                        Z_semimajor = 3*0.110169; 

                        b_AoZ_vs_Z = AoZ_vs_Z(Z, Z0, AoZ, AoZ0, AoZ_semimajor, Z_semimajor);
                        if (b_AoZ_vs_Z == true){
                            h_AoZvsZ_FRS_cut->Fill(AoZ, Z);
                            break;
                        }                        
                    }

                    Z0_plot = Z0; 
                    AoZ0_plot = AoZ0; 
                    AoZ_semimajor_plot = AoZ_semimajor;
                    Z_semimajor_plot = Z_semimajor; 
                }
            }
            if (!FRS_CUT){  
                b_AoZ_vs_Z = true;                          // To evaluate all fragments
            }

            /////////////////////////////////////////////////////////////////////////////////////////
            // TOFD charge gate selection
            bool b_tofdq = false;
            double averageEloss = 0.;

            hitTofd = new R3BTofdHitData*[TofdHitPerEvent];
            double totalEloss = 0.;

            // Checks on charge
            double minCharge = 200, maxCharge = 0;

            for(int p = 0; p < TofdHitPerEvent; p++){

                hitTofd[p] = (R3BTofdHitData*)hitTOFD->At(p);

                int TOFD_Id  = hitTofd[p]->GetDetId();     
                int bar      = hitTofd[p]->GetBarId();
                double ToF = hitTofd[p]->GetTof();
                double Eloss = hitTofd[p]->GetEloss();
                double Eloss_new;

                // Recalibrations
                if ( recalib_tofd_c0[TOFD_Id-1][bar-1]==0 && recalib_tofd_c1[TOFD_Id-1][bar-1]==0 && recalib_tofd_c2[TOFD_Id-1][bar-1]==0 ){
                    Eloss_new = Eloss;
                } 
                else {
                    Eloss_new = recalib_tofd_c0[TOFD_Id-1][bar-1] + recalib_tofd_c1[TOFD_Id-1][bar-1]*Eloss + recalib_tofd_c2[TOFD_Id-1][bar-1]*Eloss*Eloss;
                }

                // All charges should close to each other and no fragmentation happens in ToFD
                if (Eloss_new < minCharge) { minCharge = Eloss_new; }
                if (Eloss_new > maxCharge) { maxCharge = Eloss_new; }

                totalEloss += Eloss_new;

                double TOFD_X = hitTofd[p]->GetX();
                h_TOFD_X->Fill(TOFD_X);
                h_ToF->Fill(ToF);

                // Histograms per plane per bar
                switch (TOFD_Id) {
                    case 1:
                        bar_Eloss[0]->Fill(bar, Eloss);
                        bar_Eloss_rec[0]->Fill(bar, Eloss_new);
                    case 2:
                        bar_Eloss[1]->Fill(bar, Eloss);
                        bar_Eloss_rec[1]->Fill(bar, Eloss_new);
                    case 3:
                        bar_Eloss[2]->Fill(bar, Eloss);
                        bar_Eloss_rec[2]->Fill(bar, Eloss_new);
                    case 4:
                        bar_Eloss[3]->Fill(bar, Eloss);
                        bar_Eloss_rec[3]->Fill(bar, Eloss_new);
                }
            }

            // If the average charge is charge 6
            averageEloss = totalEloss / TofdHitPerEvent;

            // Evaluates the charge difference between all four hits 
            if (maxCharge - minCharge > 0.5){
                b_tofdq = false;                              
            } else {

                if( averageEloss > 5.5 && averageEloss < 6.5) {                   
                    b_tofdq = true;                           
                }

                b_tofdq = true;                    // Uncomment to evaluate all ions                            
            }

            /////////////////////////////////////////////////////////////////////////////////////////
            /////////////////////////////////////////////////////////////////////////////////////////
            // CALIFA analysis
            clusterCalifa = new R3BCalifaClusterData*[CalifaHitPerEvent];

            // Tolerances for kinematical conditions
            double tolerance_theta = 0.2;
            double tolerance_phi = 0.2;

            bool b_califa = false;

            // Required gammas to be measured
            int NhitsHIGH = 2;
            int NhitsGAMMAS = 1;

            bool califaL = false;
            bool califaR = false;
            double thetaTL = 0, thetaTR = 0, phiTR = 0, phiTL = 0, EL = 0, ER = 0, NfL = 0, NfR = 0, NsL = 0, NsR = 0;
            int CCL = 0, CCR = 0;
            double thetasum_plane = 0;

            // indices to separate low and high energy 
            int NhitsHIGH_counter = 0;
            int NhitsGAMMA_counter = 0;

            // Arrays to store the hits of high energy and low energy
            clusterCalifaHIGH = new R3BCalifaClusterData*[CalifaHitPerEvent];
            clusterCalifaGAMMA = new R3BCalifaClusterData*[CalifaHitPerEvent];

            // Separation of high and low energy hits in the two arrays clusterCalifaHIGH and clusterCalifaGAMMA
            for(int p = 0; p < CalifaHitPerEvent; p++){

                clusterCalifa[p] = (R3BCalifaClusterData*)hitCALIFA->At(p);

                double E  = clusterCalifa[p]->GetEnergy();
                double Nf = clusterCalifa[p]->GetNf();
                double Ns = clusterCalifa[p]->GetNs();
                int CC = clusterCalifa[p]->GetMotherCrystal();
                double theta = clusterCalifa[p]->GetTheta();
                double phi   = clusterCalifa[p]->GetPhi();
                uint8_t clustertype = clusterCalifa[p]->GetClusterType();


                if (clustertype == 0){
                    clusterCalifaHIGH[NhitsHIGH_counter] = clusterCalifa[p];
                    NhitsHIGH_counter++; 
                }
                else if (clustertype == 1) {
                    clusterCalifaGAMMA[NhitsGAMMA_counter] = clusterCalifa[p];
                    NhitsGAMMA_counter++;              
                }
            }

            /////////////////////////////////////////////////////////////////////////////////////////////////////////////
            // Conditional on the right hits of particles and gammas
            if (NhitsHIGH_counter == NhitsHIGH && NhitsGAMMA_counter== NhitsGAMMAS){
            // if (NhitsHIGH_counter == NhitsHIGH ){

                // Loop over the high energy hits and see if they are kinematically correlated as particles
                for(int p = 0; p < NhitsHIGH; p++){

                    // clusterCalifaHIGH[p] = (R3BCalifaClusterData*)hitCALIFA->At(p);

                    double E  = clusterCalifaHIGH[p]->GetEnergy();
                    double Nf = clusterCalifaHIGH[p]->GetNf();
                    double Ns = clusterCalifaHIGH[p]->GetNs();
                    int CC = clusterCalifaHIGH[p]->GetMotherCrystal();
                    double theta = clusterCalifaHIGH[p]->GetTheta();
                    double phi   = clusterCalifaHIGH[p]->GetPhi();

                    // ----------------------------------------------------------------------------------------------------
                    if ( (phi < 1.5707 && phi > -1.5707) ){

                        califaL = true;
                        thetaTL = theta;
                        thetasum_plane += thetaTL;
                        phiTL = phi;
                        EL = E;
                        CCL = CC;
                        NfL = Nf;
                        NsL = Ns;
                    }

                    // ----------------------------------------------------------------------------------------------------
                    if ( (phi>1.5707 || phi<-1.5707) ){ 
                                                        
                        califaR = true;
                        thetaTR = theta;
                        thetasum_plane += thetaTR;
                        phiTR = phi;
                        ER = E;
                        CCR = CC;
                        NfR = Nf;
                        NsR = Ns;
                    }
                }

                // ----------------------------------------------------------------------------------------------------
                // Conditionals on energy and kinematics
                if ( califaR == true && califaL == true){
                    if ( EL >= 20000 && ER >= 20000){
                        if (  abs( abs(phiTL) + abs(phiTR) - 3.1415926535)  < tolerance_phi) {
                            if (  abs( abs(thetaTL) + abs(thetaTR) - 1.41372)  < tolerance_theta) {    // Condition only for the (p,2p) reaction

                                // ----------------------------------------------------------------------------------------------------
                                h_CALIFATHETA->Fill(thetaTL,thetaTR);
                                h_CALIFAPHI->Fill(phiTL,phiTR);
                                h_CALIFATHETASUM->Fill(thetasum_plane);
                                h_CALIFAECORR->Fill(EL,ER);
                                h_CALIFAE->Fill(EL+ER);

                                h_Califa_CC->Fill(CCR);
                                h_Califa_Ns->Fill(NsR);
                                h_Califa_Nf->Fill(NfR);
                                h_Califa_Ns_Nf->Fill(NfR,NsR);

                                h_Califa_CC->Fill(CCL);
                                h_Califa_Ns->Fill(NsL);
                                h_Califa_Nf->Fill(NfL);
                                h_Califa_Ns_Nf->Fill(NfL,NsL);

                                // If the kinematical conditions are satisfied then set he califa event to true
                                b_califa = true;

                                if ( (NfR+NsR)>0 ){
                                    h_Califa_Components->Fill(NfR+NsR, NfR/(NfR+NsR));
                                }

                                if ( (NfL+NsL)>0 ){
                                    h_Califa_Components->Fill(NfL+NsL, NfL/(NfL+NsL));
                                }
                                
                            }
                        }               
                    }
                }
            }

            // If there is an event in califa, incomming and tofd
            if ( b_tofdq == true && b_AoZ_vs_Z == true && b_califa == true){

                good_events++;

                /////////////////////////////////////////////////////////////////////////////////////////
                // LOS hit x-position analysis

                double LOS_X;
                
                hitLos = new R3BLosHitData*[LosHitPerEvent];
                
                for(int p = 0; p < LosHitPerEvent; p++){

                    hitLos[p] =(R3BLosHitData*)hitLOS->At(p);
                    LOS_X = hitLos[p]->GetX_cm();
                    h_LOS_X->Fill(LOS_X);                                               // <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
                    LOS_hit.push_back(hitLos[p]); 
                }

                /////////////////////////////////////////////////////////////////////////////////////////
                // MWPC hit x-position analysis

                double MWPC1_X;
                
                hitMwpc1 = new R3BMwpcHitData*[Mwpc1HitPerEvent];
                
                for(int p = 0; p < Mwpc1HitPerEvent; p++){

                    hitMwpc1[p] =(R3BMwpcHitData*)hitMWPC1->At(p);
                    MWPC1_X = hitMwpc1[p]->GetX();
                    h_MWPC1_X->Fill(MWPC1_X);                                               // <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
                    MWPC1_hit.push_back(hitMwpc1[p]); 
                }
        
                /////////////////////////////////////////////////////////////////////////////////////////
                // Fibers analysis and correlations

                hitFi32 = new R3BFiberMAPMTHitData*[Fi32HitPerEvent];
                double hitFI32_X;

                for(int p = 0; p < Fi32HitPerEvent; p++){

                    hitFi32[p] =(R3BFiberMAPMTHitData*)hitFI32->At(p);
                    auto* hit32 = static_cast<R3BFiberMAPMTHitData*>(hitFI32->At(p));
                    hitFI32_X = hitFi32[p]->GetX();
                    h_FI32_X->Fill(hitFI32_X);                                                            // <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<

                    /////////////////////////////////////////////////////////////////////////////////////////
                    // Correlation with FIB31
                    if( Fi31HitPerEvent == 1 ){

                        hitFi31 = new R3BFiberMAPMTHitData*[Fi31HitPerEvent];
                        double hitFI31_X;

                        for(int q = 0; q < Fi31HitPerEvent; q++){

                            hitFi31[q] =(R3BFiberMAPMTHitData*)hitFI31->At(q);
                            auto* hit31 = static_cast<R3BFiberMAPMTHitData*>(hitFI31->At(q));

                            hitFI31_X = hitFi31[q]->GetX() + FIB31frame_to_FIB32frame; 

                            h_FI31_X->Fill(hitFI31_X);                                                    // <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<

                            h_FI33_FI31_combined_FI32_X->Fill(hitFI32_X, hitFI31_X);                      // <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
                            h_FI31_FI32_X->Fill(hitFI32_X, hitFI31_X);                                    // <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
                            h_FICOMB_X->Fill(hitFI31_X);                                                  // <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<

                            // Correlation condition
                            if ( (hitFI31_X>1.3*hitFI32_X-4) && (hitFI31_X<1.3*hitFI32_X+4) ){  

                                h_FIB31_FIB33_combined_FIB32_area->Fill( hitFI32_X , hitFI31_X);          // <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<

                                FI31_corr_hit.push_back(*hit31);
                                FI32_corr_hit.push_back(*hit32);
                            }
                        }
                    }

                    /////////////////////////////////////////////////////////////////////////////////////////
                    // Correlation with FIB33
                    if( Fi33HitPerEvent == 1 ){

                        hitFi33 = new R3BFiberMAPMTHitData*[Fi33HitPerEvent];
                        double hitFI33_X;

                        for(int q = 0; q < Fi33HitPerEvent; q++){

                            hitFi33[q] =(R3BFiberMAPMTHitData*)hitFI33->At(q);
                            auto* hit33 = static_cast<R3BFiberMAPMTHitData*>(hitFI33->At(q));

                            hitFI33_X = hitFi33[q]->GetX() + FIB33frame_to_FIB32frame;  

                            h_FI33_X->Fill(hitFI33_X);                                                    // <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<

                            h_FI33_FI31_combined_FI32_X->Fill(hitFI32_X, hitFI33_X);                      // <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
                            h_FI33_FI32_X->Fill(hitFI32_X, hitFI33_X);                                    // <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
                            h_FICOMB_X->Fill(hitFI33_X);                                                  // <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<

                            // Correlation condition
                            if ( (hitFI33_X>1.3*hitFI32_X-4) && (hitFI33_X<1.3*hitFI32_X+4) ){  

                                h_FIB31_FIB33_combined_FIB32_area->Fill( hitFI32_X , hitFI33_X);          // <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<

                                FI33_corr_hit.push_back(*hit33);
                                FI32_corr_hit.push_back(*hit32);
                            }
                        }
                    }  
                }

                // Conditional of correlated hits
                if ( MWPC1_hit.size()>0 && (FI33_corr_hit.size()>0 || FI31_corr_hit.size()>0) && FI32_corr_hit.size()>0 ){

                    if (FI33_corr_hit.size()>0 && FI31_corr_hit.size()== 0){
                        h_MWPC1_FI31_FI33_X_single_corr->Fill( MWPC1_hit[0]->GetX() , FI33_corr_hit[0].GetX() + FIB33frame_to_FIB32frame );
                    }
                    if (FI31_corr_hit.size()>0 && FI33_corr_hit.size()== 0){
                        h_MWPC1_FI31_FI33_X_single_corr->Fill( MWPC1_hit[0]->GetX() , FI31_corr_hit[0].GetX() + FIB31frame_to_FIB32frame );
                    }

                    h_MWPC1_FI32_X_single_corr->Fill( MWPC1_hit[0]->GetX() , FI32_corr_hit[0].GetX());

                    if (FI33_corr_hit.size()>0 && FI31_corr_hit.size()>0 && FI32_corr_hit.size()>0){

                        // Calculation of area
                        double x0 = FI32_corr_hit[0].GetX();
                        double z0 = 0.0;
                        double x1 = FI33_corr_hit[0].GetX()+FIB33frame_to_FIB32frame;
                        double z1 = 100.0;
                        double x2 = FI31_corr_hit[0].GetX()+FIB31frame_to_FIB32frame;
                        double z2 = 117.5;
                        double triangle_area = TriangleArea(x0, z0, x1, z1, x2, z2);

                        h_area->Fill( triangle_area );
                        
                        if (triangle_area < 150){
                            h_MWPC1_FI31_FI33_X_single_corr->Fill( MWPC1_hit[0]->GetX() , FI31_corr_hit[0].GetX()+FIB31frame_to_FIB32frame);
                        }
                    }
                }
            }        // ----> ToFD condition

            // MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF

            // Setting the detector hit positions 
            if( MWPC1_hit.size()>0 && FI32_corr_hit.size()>0 && (FI33_corr_hit.size()>0 || FI31_corr_hit.size()>0) ){

                // This loop appends a single hit in FI32 and FI31 and then considers FI32 and FI33 separately
                for (int mult = 1; mult <= FI32_corr_hit.size(); mult++){

                    // Corrections for parallel transport of the trajectory so that MWPC1 peak is at zero
                    //                                                       MWPC_avrg < 0 so this term is positive as it should be
                    Candidate.mwpc1_dhit.SetXYZ( MWPC1_hit[0]->GetX()/10.0 - MWPC_avrg/10.0  , 0., 0.);          // MWPC1_hit[0]->GetX())/10 +6.8, (MWPC1_hit[0]->GetY())/10.
                    
                    // This case covers the hit in both 31 and 33
                    if (FI33_corr_hit.size()>0 && FI31_corr_hit.size() == 0){
                        
                        double X_33_cframe = FI33_corr_hit[0].GetX()+FIB33frame_to_FIB32frame;
                        double X_32_cframe = (FI32_corr_hit[mult-1].GetX());

                        Candidate.fi32_dhit.SetXYZ((FI32_corr_hit[mult-1].GetX()), 0., 0.);                               // -1*FI32_corr_hit[mult-1].GetX() ?? FI32_corr_hit[mult-1].GetY()
                        Candidate.fi33_dhit.SetXYZ( FI33_corr_hit[0].GetX() + FIB33frame_to_FIB32frame, 0., 0.);       // -1*FI33_corr_hit[0].GetX()+26.4-5  ??  FI33_corr_hit[0].GetY()        
                        Candidate.fi31_dhit.SetXYZ(std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::quiet_NaN());                                                        // -1*FI32_corr_hit[mult-1].GetX() ?? FI32_corr_hit[mult-1].GetY()
                    }

                    if (FI31_corr_hit.size()>0 && FI33_corr_hit.size()==0){

                        // Convention of projecting on FIB33
                        double X_31_cframe = FI31_corr_hit[0].GetX() + FIB31frame_to_FIB32frame;
                        double X_32_cframe = (FI32_corr_hit[mult-1].GetX());
                        
                        Candidate.fi32_dhit.SetXYZ((FI32_corr_hit[mult-1].GetX()), 0., 0.);   
                        Candidate.fi33_dhit.SetXYZ(std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::quiet_NaN());                                                        // -1*FI32_corr_hit[mult-1].GetX() ?? FI32_corr_hit[mult-1].GetY()
                        Candidate.fi31_dhit.SetXYZ( FI31_corr_hit[0].GetX() + FIB31frame_to_FIB32frame, 0., 0.);           // -1*FI31_corr_hit[0].GetX()-26.4+5  ?? FI31_corr_hit[0].GetY()
                    }

                    Candidate.tofd_dhit.SetXYZ(0. , 0. , 0.);    // Ignore tofd for now
                    mdf_tracks.push_back(Candidate);
                }

                if(mdf_tracks.size()>0){ 
                    for(auto & t : mdf_tracks){    
                            
                        t.mwpc1_lab = t.mwpc1_dhit;
                        t.fi32_lab = t.fi32_dhit;
                        t.fi33_lab = t.fi33_dhit;
                        t.fi31_lab = t.fi31_dhit;

                        // This will transform "det_point" vectors into lab frame
                        // Optimized values are set in the header file as the offsets
                        
                        TransformPoint(t.mwpc1_lab, mwpc1_angles + mwpc1_ang_offset ,
                                                    mwpc1_position + mwpc1_pos_offset);

                        TransformPoint(t.fi32_lab,  fi32_angles + fi32_ang_offset ,
                                                    fi32_position + fi32_pos_offset );

                        TransformPoint(t.fi33_lab,  fi33_angles + fi33_ang_offset ,
                                                    fi33_position + fi33_pos_offset );

                        TransformPoint(t.fi31_lab,  fi31_angles + fi31_ang_offset ,
                                                    fi31_position + fi31_pos_offset );

                        if (std::isnan(t.fi33_lab.X()) && std::isnan(t.fi33_lab.Y()) && std::isnan(t.fi33_lab.Z())) { 
                            t.PoQ_mdf = CalculatePoQ(t.mwpc1_lab, t.fi31_lab, t.fi32_lab, Actual_Current, Reference_Current, MDF_PoQ); 
                        }  
                        
                        if (std::isnan(t.fi31_lab.X()) && std::isnan(t.fi31_lab.Y()) && std::isnan(t.fi31_lab.Z())) { 
                            t.PoQ_mdf = CalculatePoQ(t.mwpc1_lab, t.fi33_lab, t.fi32_lab, Actual_Current, Reference_Current, MDF_PoQ); 
                        }          
                                                                
                        mwpc1.x = t.mwpc1_lab.X();
                        mwpc1.z = t.mwpc1_lab.Z();

                        fib32.x = t.fi32_lab.X();                     
                        fib32.z = t.fi32_lab.Z();

                        if (std::isnan(t.fi33_lab.X()) && std::isnan(t.fi33_lab.Y()) && std::isnan(t.fi33_lab.Z())) { 
                            fib3133.x = t.fi31_lab.X(); 
                            fib3133.x = t.fi33_lab.Z();                   
                        }  
                        
                        if (std::isnan(t.fi31_lab.X()) && std::isnan(t.fi31_lab.Y()) && std::isnan(t.fi31_lab.Z())) { 
                            fib3133.x = t.fi33_lab.X(); 
                            fib3133.x = t.fi33_lab.Z();                 
                        }    

                        detectorTree->Fill();

                        // PoQ calculated values
                        h_PoQ->Fill(t.PoQ_mdf);
                        h_PoQvsQ->Fill(t.PoQ_mdf, averageEloss);

                        // cout << "MDF flightpath:" << t.PoQ_mdf << endl;

                        // Brho calculated values
                        h_Brho->Fill(FRSBrho, factor_b*t.PoQ_mdf);
                        h_Beta->Fill(FRSBeta, factor_b*t.PoQ_mdf);

                        // Calculation of A/Q using FRS beta
                        double AoQ_FRS = t.PoQ_mdf*(1)/(FRSgamma*FRSBeta*mu);
                        h_AoQ->Fill(AoQ_FRS);
                        h_AoQvsQ->Fill(AoQ_FRS, averageEloss);

                        if (   2<AoQ_FRS && AoQ_FRS<2.2    &&    4.5<averageEloss && averageEloss<5.5){

                            h_AoQvsQ_cut->Fill(AoQ_FRS, averageEloss);

                            // If all conditions are satisfied then append the potential gammas                                               
                            for(int r = 0; r < NhitsGAMMA_counter; r++){

                                double E_gamma  = clusterCalifaGAMMA[r]->GetEnergy();
                                double Nf_gamma = clusterCalifaGAMMA[r]->GetNf();
                                double Ns_gamma = clusterCalifaGAMMA[r]->GetNs();
                                int CC_gamma = clusterCalifaGAMMA[r]->GetMotherCrystal();
                                double theta_gamma = clusterCalifaGAMMA[r]->GetTheta();
                                double phi_gamma   = clusterCalifaGAMMA[r]->GetPhi();
                                double EDopler_gamma = E_gamma*FRSgamma*(1-FRSBeta*std::cos(theta_gamma));

                                if (theta_gamma<0.8){
                                    h_Califa_GAMMAS->Fill(EDopler_gamma);
                                    h_Califa_energy_theta->Fill(theta_gamma, E_gamma);
                                    h_Califa_energy_theta_doppler->Fill(theta_gamma, EDopler_gamma);
                                }
                            }
                        }

                        // double AoQ_cons = t.PoQ_mdf*(1)/(gamma_b*beta_b*mu);
                        // h_AoQ->Fill(AoQ_cons);
                        // h_AoQvsQ->Fill(AoQ_cons, averageEloss);
                    }    
                }               
            }
            // MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF-MDF

        }          // ----> Hits events condition
    }              // ----> Loop over events

    if (FRS_CUT){

        // Fit a Gaussian
        Gaussian2DFitResult fit;

        if (incommingC== "10C") {
            fit = FitGaussian2DInRegion(h_AoZvsZ_FRS, 1.66, 1.68, 5.5, 6.5);                
        }
        else if (incommingC== "11C") {
            fit = FitGaussian2DInRegion(h_AoZvsZ_FRS, 1.83, 1.842, 5.5, 6.5);                
        }
        else if (incommingC== "12Cp") { 
            fit = FitGaussian2DInRegion(h_AoZvsZ_FRS, 1.99, 2.01, 5.5, 6.5);
        }
        else if (incommingC== "12Cs") { 
            fit = FitGaussian2DInRegion(h_AoZvsZ_FRS, 1.99, 2.01, 5.5, 6.5);
        }
        else if (incommingC== "13C") {
            fit = FitGaussian2DInRegion(h_AoZvsZ_FRS, 2.165, 2.175, 5.5, 6.5);                
        }
        else if (incommingC== "14C") { 
            fit = FitGaussian2DInRegion(h_AoZvsZ_FRS, 2.334, 2.346, 5.5, 6.5);
        }
        else if (incommingC== "16C") { 
            fit = FitGaussian2DInRegion(h_AoZvsZ_FRS, 2.65, 2.67, 5.5, 6.5);
        }

        if (fit.ok) {
            std::cout << "Amplitude = " << fit.amplitude << std::endl;
            std::cout << "MeanX     = " << fit.meanX << " +/- " << fit.meanXErr << std::endl;
            std::cout << "SigmaX    = " << fit.sigmaX << " +/- " << fit.sigmaXErr << std::endl;
            std::cout << "MeanY     = " << fit.meanY << " +/- " << fit.meanYErr << std::endl;
            std::cout << "SigmaY    = " << fit.sigmaY << " +/- " << fit.sigmaYErr << std::endl;
        }
    }

    // Prints of data
    cout << "Good events: " << good_events << endl;
    cout << "Collinear events: " << collinear << endl;
    cout << "Non-collinear events: " << noncollinear << endl;
    cout << "Events with one hit at all fibers: " << evts1 << endl;
    cout << "Events with one hit at all fibers and MWPC1: " << evts2 << endl;
    cout << "Events with one hit at all fibers, MWPC1 and LOS: " << evts3 << endl;
    cout << "Events with one hit at all fibers, MWPC1, LOS and ToFD: " << evts4 << endl;
    cout << "Events with one hit at all fibers, MWPC1, LOS and 4 or 5 hits in ToFD: " << evts5 << endl;
    cout << "Average of MWPC X-positions:" << MWPC_avrg << endl;

    TCanvas* c_hits_FI31  = new TCanvas();
    c_hits_FI31->cd(1);
    h_hits_FI31->Draw("hist");

    TCanvas* c_hits_FI32  = new TCanvas();
    c_hits_FI32->cd(1);
    h_hits_FI32->Draw("hist");

    TCanvas* c_hits_FI33  = new TCanvas();
    c_hits_FI33->cd(1);
    h_hits_FI33->Draw("hist");

    TCanvas* c_hits_MWPC1  = new TCanvas();
    c_hits_MWPC1->cd(1);
    h_hits_MWPC1->Draw("hist");

    TCanvas* c_hits_TOFD  = new TCanvas();
    c_hits_TOFD->cd(1);
    h_hits_TOFD->Draw("hist");

    TCanvas* c_hits_FRS  = new TCanvas();
    c_hits_FRS->cd(1);
    h_hits_FRS->Draw("hist");

    TCanvas* c_hits_LOS  = new TCanvas();
    c_hits_LOS->cd(1);
    h_hits_LOS->Draw("hist");

    TCanvas* c_PoQ  = new TCanvas();
    c_PoQ->cd(1);
    h_PoQ->Draw("hist");

    TCanvas* c_AoQ  = new TCanvas();
    c_AoQ->cd(1);
    h_AoQ->Draw("hist");

    TCanvas* c_LOS_X  = new TCanvas();
    c_LOS_X->cd(1);
    h_LOS_X->Draw("hist");

    TCanvas* c_MWPC1_X  = new TCanvas();
    c_MWPC1_X->cd(1);
    h_MWPC1_X->Draw("hist");    

    TCanvas* c_FI32_X  = new TCanvas();
    c_FI32_X->cd(1);
    h_FI32_X->Draw("hist");

    TCanvas* c_FI31_X  = new TCanvas();
    c_FI31_X->cd(1);
    h_FI31_X->Draw("hist");

    TCanvas* c_FI33_X  = new TCanvas();
    c_FI33_X->cd(1);
    h_FI33_X->Draw("hist");

    TCanvas* c_FICOMB_X  = new TCanvas();
    c_FICOMB_X->cd(1);
    h_FICOMB_X->Draw("hist");

    // Original histograms
    TCanvas* c_bar_Eloss0 = new TCanvas();
    c_bar_Eloss0->cd(1);
    bar_Eloss[0]->Draw("colz");

    TCanvas* c_bar_Eloss1 = new TCanvas();
    c_bar_Eloss1->cd(1);
    bar_Eloss[1]->Draw("colz");

    TCanvas* c_bar_Eloss2 = new TCanvas();
    c_bar_Eloss2->cd(1);
    bar_Eloss[2]->Draw("colz");

    TCanvas* c_bar_Eloss3 = new TCanvas();
    c_bar_Eloss3->cd(1);
    bar_Eloss[3]->Draw("colz");

    // Recalibrated histograms
    TCanvas* c_bar_Eloss_rec0 = new TCanvas();
    c_bar_Eloss_rec0->cd(1);
    bar_Eloss_rec[0]->Draw("colz");

    TCanvas* c_bar_Eloss_rec1 = new TCanvas();
    c_bar_Eloss_rec1->cd(1);
    bar_Eloss_rec[1]->Draw("colz");

    TCanvas* c_bar_Eloss_rec2 = new TCanvas();
    c_bar_Eloss_rec2->cd(1);
    bar_Eloss_rec[2]->Draw("colz");

    TCanvas* c_bar_Eloss_rec3 = new TCanvas();
    c_bar_Eloss_rec3->cd(1);
    bar_Eloss_rec[3]->Draw("colz");

    TCanvas* c_ToF  = new TCanvas();
    c_ToF->cd(1);
    h_ToF->Draw("hist");

    ///////////////////////////////////////////////////////////////////

    double m3 = 1.3;
    double b3 = 0;
    double x1_3 = h_FI33_FI31_combined_FI32_X->GetXaxis()->GetXmin();
    double x2_3 = h_FI33_FI31_combined_FI32_X->GetXaxis()->GetXmax();
    double y1_3 = m3*x1_3 + b3;
    double y2_3 = m3*x2_3 + b3;

    TCanvas *c3 = new TCanvas();
    h_FI33_FI31_combined_FI32_X->Draw("colz");

    TLine *line3 = new TLine(x1_3, y1_3, x2_3, y2_3);
    line3->SetLineColor(kRed);
    line3->SetLineWidth(2);
    line3->Draw("same");

    TF1 *f3 = new TF1("line3", "[0]*x + [1]", x1_3, x2_3);
    f3->SetParameters(m3, b3);
    f3->SetLineColor(kRed);
    f3->SetLineWidth(1);

    h_FI33_FI31_combined_FI32_X->Draw("colz");
    f3->Draw("same");

    // ///////////////////////////////////////////////////////////////////

    TCanvas* c_MWPC1_FI32_X_single_corr = new TCanvas();
    c_MWPC1_FI32_X_single_corr->cd(1);
    h_MWPC1_FI32_X_single_corr->Draw("colz");

    TCanvas* c_FI33_FI32_X = new TCanvas();
    c_FI33_FI32_X->cd(1);
    h_FI33_FI32_X->Draw("colz");

    TCanvas* c_FI31_FI32_X = new TCanvas();
    c_FI31_FI32_X->cd(1);
    h_FI31_FI32_X->Draw("colz");

    TCanvas* c_FIB31_FIB33_combined_FIB32_area = new TCanvas();
    c_FIB31_FIB33_combined_FIB32_area->cd(1);
    h_FIB31_FIB33_combined_FIB32_area->Draw("colz");

    TCanvas* c_MWPC1_FI31_FI33_X_single_corr = new TCanvas();
    c_MWPC1_FI31_FI33_X_single_corr->cd(1);
    h_MWPC1_FI31_FI33_X_single_corr->Draw("colz");

    TCanvas* c_area = new TCanvas();
    c_area->cd(1);
    h_area->Draw("hist");

    // Save all isotope-specific MDF output to disk when the macro finishes
    if (gSystem) {
    gSystem->mkdir(outputRootDir, kTRUE);
    gSystem->mkdir(outputPngDir, kTRUE);
    }

    TCanvas* C_PoQvsQ = new TCanvas();
    C_PoQvsQ->cd(1);
    h_PoQvsQ->Draw("colz");

    TCanvas* C_AoQvsQ = new TCanvas();
    C_AoQvsQ->cd(1);
    h_AoQvsQ->Draw("colz");

    TCanvas* C_AoQvsQ_cut = new TCanvas();
    C_AoQvsQ_cut->cd(1);
    h_AoQvsQ_cut->Draw("colz");

    TCanvas* c_AoZvsZ_FRS = new TCanvas();
    c_AoZvsZ_FRS->cd(1);
    h_AoZvsZ_FRS->Draw("colz");

    TCanvas* C_Brho = new TCanvas();
    C_Brho->cd(1);
    h_Brho->Draw("colz");

    TCanvas* C_Beta = new TCanvas();
    C_Beta->cd(1);
    h_Beta->Draw("colz");

    // ===========================================================================================
    // ===========================================================================================

    TCanvas* c_Califa_hits  = new TCanvas();
    c_Califa_hits->cd(1);
    h_Califa_hits->Draw("hist");

    TCanvas* c_Califa_Ns  = new TCanvas();
    c_Califa_Ns->cd(1);
    h_Califa_Ns->Draw("hist");

    TCanvas* c_Califa_Nf  = new TCanvas();
    c_Califa_Nf->cd(1);
    h_Califa_Nf->Draw("hist");

    TCanvas* c_Califa_Ns_Nf = new TCanvas();
    c_Califa_Ns_Nf->cd(1);
    h_Califa_Ns_Nf->Draw("colz");

    TCanvas* c_Califa_CC  = new TCanvas();
    c_Califa_CC->cd(1);
    h_Califa_CC->Draw("hist");

    TCanvas* c_Califa_GAMMAS  = new TCanvas();
    c_Califa_GAMMAS->cd(1);
    h_Califa_GAMMAS->Draw("hist");

    TCanvas* c_Califa_energy_theta  = new TCanvas();
    c_Califa_energy_theta->cd(1);
    h_Califa_energy_theta->Draw("colz");

    TCanvas* c_Califa_energy_theta_doppler  = new TCanvas();
    c_Califa_energy_theta_doppler->cd(1);
    h_Califa_energy_theta_doppler->Draw("colz");

    // ===========================================================================================
    TCanvas* c_Califa_Components = new TCanvas();
    c_Califa_Components->cd(1);
    h_Califa_Components->Draw("colz");

    TCanvas* c_CALIFAE = new TCanvas();
    c_CALIFAE->cd(1);
    h_CALIFAE->Draw("hist");

    TCanvas* c_CALIFAECORR = new TCanvas();
    c_CALIFAECORR->cd(1);
    h_CALIFAECORR->Draw("colz");

    TCanvas* c_CALIFATHETASUM = new TCanvas();
    c_CALIFATHETASUM->cd(1);
    h_CALIFATHETASUM->Draw("hist");


    TCanvas* c_CALIFATHETA = new TCanvas();
    c_CALIFATHETA->cd(1);
    h_CALIFATHETA->Draw("colz");

    TCanvas* c_CALIFAPHI = new TCanvas();
    c_CALIFAPHI->cd(1);
    h_CALIFAPHI->Draw("colz");

    if (FRS_CUT){
        TEllipse* ellipse_AoZvsZ_FRS = new TEllipse(AoZ0_plot, Z0_plot, AoZ_semimajor_plot, Z_semimajor_plot);
        ellipse_AoZvsZ_FRS->SetLineColor(kRed);
        ellipse_AoZvsZ_FRS->SetLineWidth(2);
        ellipse_AoZvsZ_FRS->SetFillStyle(0);
        ellipse_AoZvsZ_FRS->Draw("same");
    }

    TCanvas* c_AoZvsZ_FRS_cut = new TCanvas();
    c_AoZvsZ_FRS_cut->cd(1);
    h_AoZvsZ_FRS_cut->Draw("colz");

    // Create ROOT file for interactive browsing
    TFile* rootFile = new TFile(outputRootFile, "RECREATE");

    // Write canvases
    c_hits_FI31->Write();
    c_hits_FI32->Write();
    c_hits_FI33->Write();
    c_hits_MWPC1->Write();
    c_hits_TOFD->Write();
    c_hits_LOS->Write();
    // c1->Write();
    c3->Write();
    c_area->Write();
    c_MWPC1_FI32_X_single_corr->Write();
    c_FI33_FI32_X->Write();
    c_FI31_FI32_X->Write();
    c_FIB31_FIB33_combined_FIB32_area->Write();
    c_MWPC1_FI31_FI33_X_single_corr->Write();

    // Write histograms
    h_MWPC1_X->Write();
    h_FI31_X->Write();
    h_FI32_X->Write();
    h_FI33_X->Write();
    h_FICOMB_X->Write();
    h_TOFD_X->Write();
    h_hits_MWPC1->Write();
    h_hits_FI31->Write();
    h_hits_FI32->Write();
    h_hits_FI33->Write();
    h_hits_TOFD->Write();
    h_hits_FRS->Write();
    h_hits_LOS->Write();
    h_FI33_FI32_X->Write();
    h_FI31_FI32_X->Write();
    h_FI33_FI31_combined_FI32_X->Write();
    h_FIB31_FIB33_combined_FIB32_area->Write();
    h_MWPC1_FI31_FI33_X_single_corr->Write();
    h_MWPC1_FI32_X_single_corr->Write();
    h_PoQ->Write();
    h_PoQvsQ->Write();
    h_AoQ->Write();
    h_AoQvsQ->Write();
    h_AoQvsQ_cut->Write();
    h_AoZvsZ_FRS->Write();
    h_AoZvsZ_FRS_cut->Write();
    bar_Eloss[0]->Write();
    bar_Eloss[1]->Write();
    bar_Eloss[2]->Write();
    bar_Eloss[3]->Write();
    bar_Eloss_rec[0]->Write();
    bar_Eloss_rec[1]->Write();
    bar_Eloss_rec[2]->Write();
    bar_Eloss_rec[3]->Write();
    h_Brho->Write();
    h_Beta->Write();
    h_ToF->Write();
    h_Califa_Components->Write();
    h_Califa_hits->Write();
    h_Califa_Ns->Write();
    h_Califa_Nf->Write();
    h_Califa_Ns_Nf->Write();
    h_Califa_CC->Write();
    h_Califa_GAMMAS->Write();
    h_Califa_energy_theta->Write();
    h_Califa_energy_theta_doppler->Write();
    h_CALIFAE->Write();
    h_CALIFATHETA->Write();
    h_CALIFAPHI->Write();
    h_CALIFAECORR->Write();
    h_CALIFATHETASUM->Write();

    rootFile->Close();

    // Save PNG output
    c_hits_FI31->SaveAs(Form("%s/hits_FI31.png", outputPngDir.Data()));
    c_hits_FI32->SaveAs(Form("%s/hits_FI32.png", outputPngDir.Data()));
    c_hits_FI33->SaveAs(Form("%s/hits_FI33.png", outputPngDir.Data()));
    c_hits_MWPC1->SaveAs(Form("%s/hits_MWPC1.png", outputPngDir.Data()));
    c_hits_TOFD->SaveAs(Form("%s/hits_TOFD.png", outputPngDir.Data()));
    c_hits_LOS->SaveAs(Form("%s/hits_LOS.png", outputPngDir.Data()));
    c3->SaveAs(Form("%s/FI33_FI31_combined_FI32_correlation.png", outputPngDir.Data()));
    c_FI31_FI32_X->SaveAs(Form("%s/FI31_FI32_X.png", outputPngDir.Data()));
    c_FIB31_FIB33_combined_FIB32_area->SaveAs(Form("%s/FIB31_FIB33_combined_FIB32_area.png", outputPngDir.Data()));
    c_MWPC1_FI31_FI33_X_single_corr->SaveAs(Form("%s/MWPC1_FI31_FI33_X_single_corr.png", outputPngDir.Data()));
    c_area->SaveAs(Form("%s/area.png", outputPngDir.Data()));

    detectorFile->cd();
    detectorTree->Write();
    detectorFile->Close();
}
