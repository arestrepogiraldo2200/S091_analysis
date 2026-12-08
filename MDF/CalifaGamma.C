// Components speed
#include <cmath>
#include <TF1.h>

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

#include "TH2D.h"
#include "TH1D.h"
#include "TSpectrum.h"
#include <vector>
#include <algorithm>

// Function to slice the histogram
void SlicePeaks(TH2D* h2, std::vector<double>& xs, std::vector<double>& ys, int binsPerSlice = 100, double xmin = 0, double xmax = 900000, double minEntries = 1){
    
    xs.clear(); ys.clear();
    int b0 = h2->GetXaxis()->FindBin(xmin), b1 = h2->GetXaxis()->FindBin(xmax);

    for (int ix = b0; ix + binsPerSlice - 1 <= b1; ix += binsPerSlice){
        int ixe = ix + binsPerSlice - 1;
        double xc = 0.5 * (h2->GetXaxis()->GetBinLowEdge(ix) + h2->GetXaxis()->GetBinUpEdge(ixe));

        TH1D* p = h2->ProjectionY(Form("slice_%d", ix), ix, ixe);   // Vertical slice
        if (p->GetEntries() < minEntries) { delete p; continue; }
        p->Rebin(2);

        TSpectrum s(5);
        int n = s.Search(p, 2, "nodraw", 0.1);                     // sigma, option, threshold (fraction of max)
        if (n > 0) {
            double* px = s.GetPositionX();
            xs.push_back(xc);
            ys.push_back(*std::max_element(px, px + n));          // peak with highest Y

            //cout << "Peak found" << endl;
            cout << xc << " " << *std::max_element(px, px + n) << endl; 

        } else {

            //cout << "No peak found!!!!!!!!!!!!!" << endl;
            double pk = p->GetBinCenter(p->GetMaximumBin());
            double rms = p->GetRMS();

            if (rms <= 0) rms = p->GetBinWidth(1) * 5;
            TF1 g("g_slice", "gaus", pk - 2 * rms, pk + 2 * rms);
            g.SetParameters(p->GetMaximum(), pk, rms);
            int status = p->Fit(&g, "QN0R");
            double mean = g.GetParameter(1);

            xs.push_back(xc);
            // Last resort: if the fit failed, use the mean of all entries in the slice
            double yval = (status == 0 && std::isfinite(mean)) ? mean : p->GetMean();
            ys.push_back(yval);

            cout << xc << " " << yval << endl; 
        }
        delete p;  
    }
}

// When getting a specific crystal
// int target_crystal = 4272;//around 5000 
// int target_crystal = 4900; 
int target_crystal = -1; 

char fname1[200], fname2[200], fname3[200], fname4[200], fname5[200], fname6[200], fname7[200], fname8[200], fname9[200], fname10[200], fname11[200], fname12[200], fname13[200], fname14[200], fname15[200], fname16[200], fname17[200], fname18[200], fname19[200], fname20[200], fname21[200], fname22[200], fname23[200], fname24[200], fname25[200], fname26[200], fname27[200];

void CalifaGamma(){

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
    // Load the root file 
    TChain* chain = new TChain("evt"); 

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

    sprintf(fname1,"./main0284_0001_unpacked_025_final.root");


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

    /////////////////////////////////////////////////////////////////////////////////////////
    // Load the branches with data as TClonesArrays 
	R3BEventHeader* header = new R3BEventHeader;    
    chain->SetBranchAddress("EventHeader.", &header);


    TClonesArray* hitCALIFA = new TClonesArray("R3BCalifaClusterData",5);
	R3BCalifaClusterData** clusterCalifa;
	chain->SetBranchAddress("CalifaClusterData", &hitCALIFA);
	Long64_t CalifaHitPerEvent = 0;  

    // Arrays to store the high energy and gamma hits
    R3BCalifaClusterData** clusterCalifaHIGH;
	R3BCalifaClusterData** clusterCalifaGAMMA;


    TClonesArray* calCALIFA = new TClonesArray("R3BCalifaCrystalCalData",5);
	R3BCalifaCrystalCalData** caldataCalifa;
	chain->SetBranchAddress("CalifaCrystalCalData", &calCALIFA);
	Long64_t CalifaCalPerEvent = 0;  


    TClonesArray*  hitLOS = new TClonesArray("R3BLosHitData",5); 
	R3BLosHitData** hitLos;            
    chain->SetBranchAddress("LosHit", &hitLOS);                        
	Long64_t LosHitPerEvent = 0;  

    TClonesArray* hitFRS = new TClonesArray("R3BFrsData",5);
    R3BFrsData** hitFrs;
    chain->SetBranchAddress("FrsData", &hitFRS);
    Long64_t FrsHitPerEvent = 0;


	Long64_t nevent = chain->GetEntries();
	cout << "Number of events in the tree: " << nevent << endl;

    /////////////////////////////////////////////////////////////////////////////////////////
	for(Long64_t e=0; e < nevent; e++){

        hitLOS->Clear();
        hitFRS->Clear();
        hitCALIFA->Clear();
        calCALIFA->Clear();
        chain->GetEvent(e);

        CalifaHitPerEvent = hitCALIFA->GetEntriesFast();
        LosHitPerEvent    = hitLOS->GetEntriesFast();
        FrsHitPerEvent    = hitFRS->GetEntriesFast();
        CalifaCalPerEvent = calCALIFA->GetEntriesFast();

        h_Califa_hits->Fill(CalifaHitPerEvent);

        /////////////////////////////////////////////////////////////////////////////////////////
        clusterCalifa = new R3BCalifaClusterData*[CalifaHitPerEvent];
        caldataCalifa = new R3BCalifaCrystalCalData*[CalifaCalPerEvent];
        
        hitFrs = new R3BFrsData*[FrsHitPerEvent];
        hitLos = new R3BLosHitData*[LosHitPerEvent];

        // Tolerances for kinematical conditions
        double tolerance_theta = 0.2;
        double tolerance_phi = 0.2;

        // Required gammas to be measured
        int NhitsHIGH = 2;
        int NhitsGAMMAS = 1;

        // ----------------------------------------------------------------------------------------------------
        if (FrsHitPerEvent ==1 && LosHitPerEvent == 1 && CalifaHitPerEvent==3) {       // Condition on two hits in Califa

            bool califaL = false;
            bool califaR = false;
            double thetaTL = 0, thetaTR = 0, phiTR = 0, phiTL = 0, EL = 0, ER = 0, NfL = 0, NfR = 0, NsL = 0, NsR = 0;
            int CCL = 0, CCR = 0;
            double thetasum_plane = 0;

            // FRS variables
            hitFrs[0] = (R3BFrsData*)hitFRS->At(0);
            double AoZ = hitFrs[0]->GetAq();                      
            double Z   = hitFrs[0]->GetZ();   
            double FRSBeta   = hitFrs[0]->GetBeta();   
            double FRSBrho   = hitFrs[0]->GetBrho(); 
            double FRSgamma  = 1.0/std::sqrt(1.0-FRSBeta*FRSBeta);
            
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
        }
    }

    // /////////////////////////////////////////////////////////////////////////////////////////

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

    TFile* fout = TFile::Open("CalifaGAMMA.root", "RECREATE");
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
    fout->Close();
}