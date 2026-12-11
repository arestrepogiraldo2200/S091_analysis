
#include <fstream>
#include <algorithm>
#include <cmath>

/////////////////////////////////////////////////////////////////////////////////////////
// Definitions of strings and histograms
char fname1[200], fname2[200], fname3[200];
int tpat;
double recalib_tofd_c0[4][44] = {{0.0}};
double recalib_tofd_c1[4][44] = {{0.0}};
double recalib_tofd_c2[4][44] = {{0.0}};

TH2F* bar_Eloss[4];
TH2F* bar_Eloss_rec[4];
TH2F* ToF_vs_Bar[4];
TH2F* ToF_vs_Bar_rec[4];

/////////////////////////////////////////////////////////////////////////////////////////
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

/////////////////////////////////////////////////////////////////////////////////////////
// Function to slice the histogram
void SlicePeaks(TH2F* h2, std::vector<double>& barIDs, std::vector<double>& peaks, double ymin = 200, double ymax = 300, double minEntries = 1){
    
    barIDs.clear(); 
    peaks.clear();
    
    // Loop through each bar (x-axis bins)
    for (int barBin = 1; barBin <= h2->GetXaxis()->GetNbins(); barBin++){
        
        // Get ToF distribution for this single bar
        TH1D* p = h2->ProjectionY(Form("tof_bar_%d", barBin), barBin, barBin);
        
        if (p->GetEntries() < minEntries) { delete p; continue; }
        
        // Restrict to y-axis range (ToF range: ymin to ymax)
        int ybin1 = p->FindBin(ymin);
        int ybin2 = p->FindBin(ymax);
        
        double pk = p->GetBinCenter(p->GetMaximumBin());
        
        // Only consider if peak is in our ToF range
        if (pk >= ymin && pk <= ymax) {
            barIDs.push_back(h2->GetXaxis()->GetBinCenter(barBin));
            peaks.push_back(pk);
            //cout << h2->GetXaxis()->GetBinCenter(barBin) << " " << pk << endl;
        }
        
        delete p;  
    }
}

/////////////////////////////////////////////////////////////////////////////////////////

double TOF_target  = 230;
int bar_target     = 22;   

/////////////////////////////////////////////////////////////////////////////////////////
void ToFD_TOF(){

    /////////////////////////////////////////////////////////////////////////////////////////
    // Setting up histograms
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

    ToF_vs_Bar[0] = new TH2F("ToF plane 1", "ToF plane 1", 44, 0, 45, 30000, 200, 300);
    ToF_vs_Bar[1] = new TH2F("ToF plane 2", "ToF plane 2", 44, 0, 45, 30000, 200, 300);
    ToF_vs_Bar[2] = new TH2F("ToF plane 3", "ToF plane 3", 44, 0, 45, 30000, 200, 300);
    ToF_vs_Bar[3] = new TH2F("ToF plane 4", "ToF plane 4", 44, 0, 45, 30000, 200, 300);

    ToF_vs_Bar_rec[0] = new TH2F("ToF plane 1 recalibrated", "ToF plane 1 recalibrated", 44, 0, 45, 30000, 200, 300);
    ToF_vs_Bar_rec[1] = new TH2F("ToF plane 2 recalibrated", "ToF plane 2 recalibrated", 44, 0, 45, 30000, 200, 300);
    ToF_vs_Bar_rec[2] = new TH2F("ToF plane 3 recalibrated", "ToF plane 3 recalibrated", 44, 0, 45, 30000, 200, 300);
    ToF_vs_Bar_rec[3] = new TH2F("ToF plane 4 recalibrated", "ToF plane 4 recalibrated", 44, 0, 45, 30000, 200, 300);

    for(int a=0; a<4; a++) {

        bar_Eloss[a]->GetXaxis()->SetTitle("Bar ID");
        bar_Eloss[a]->GetYaxis()->SetTitle("Q"); 

        bar_Eloss_rec[a]->GetXaxis()->SetTitle("Bar ID");
        bar_Eloss_rec[a]->GetYaxis()->SetTitle("Q"); 

        ToF_vs_Bar[a]->GetXaxis()->SetTitle("Bar ID");
        ToF_vs_Bar[a]->GetYaxis()->SetTitle("TOF"); 

        ToF_vs_Bar_rec[a]->GetXaxis()->SetTitle("Bar ID");
        ToF_vs_Bar_rec[a]->GetYaxis()->SetTitle("TOF"); 
    }   
    /////////////////////////////////////////////////////////////////////////////////////////

    // TOFD recalibration load of files                                         // <-------------------------
    LoadCalibrationMatrix("./recalib_tofd_c0.txt", recalib_tofd_c0);
    LoadCalibrationMatrix("./recalib_tofd_c1.txt", recalib_tofd_c1);
    LoadCalibrationMatrix("./recalib_tofd_c2.txt", recalib_tofd_c2);

    /////////////////////////////////////////////////////////////////////////////////////////
    // Load the root files

    TChain* chain = new TChain("evt");                                          // <-------------------------
    sprintf(fname1,"./main0274_0001_unpacked_los.root");
    sprintf(fname2,"./main0275_0001_unpacked_los.root");
    sprintf(fname3,"./main0276_0001_unpacked_los.root");

    chain->Reset();
    chain->Add(fname1); 
    chain->Add(fname2); 
    chain->Add(fname3); 

    // Load the branches with data as TClonesArrays 
	R3BEventHeader* header = new R3BEventHeader;    
    chain->SetBranchAddress("EventHeader.", &header);

	TClonesArray* hitTOFD = new TClonesArray("R3BTofdHitData",5);
	R3BTofdHitData** hitTofd;
	chain->SetBranchAddress("TofdHit", &hitTOFD);
	Long64_t TofdHitPerEvent = 0;  	

	Long64_t nevent = chain->GetEntries();
	cout << "Number of events in the tree: " << nevent << endl;

	for(Long64_t e=0; e < nevent; e++){

        // Cleaning the vectors 
        hitTOFD->Clear();
        chain->GetEvent(e);

        TofdHitPerEvent   = hitTOFD->GetEntriesFast();

        hitTofd = new R3BTofdHitData*[TofdHitPerEvent];
        double totalEloss = 0.;

        for(int p = 0; p < TofdHitPerEvent; p++){

            hitTofd[p] = (R3BTofdHitData*)hitTOFD->At(p);

            int TOFD_Id  = hitTofd[p]->GetDetId();     
            int bar      = hitTofd[p]->GetBarId();   
            double Eloss = hitTofd[p]->GetEloss();
            double ToF = hitTofd[p]->GetTof();

            // Recalculation of Eloss with the new parameters
            double Eloss_new = recalib_tofd_c0[TOFD_Id-1][bar-1] + recalib_tofd_c1[TOFD_Id-1][bar-1]*Eloss + recalib_tofd_c2[TOFD_Id-1][bar-1]*Eloss*Eloss;
            
            if (Eloss_new < 6.5 &&  Eloss_new > 5.5){
                    
                switch (TOFD_Id) {
                    case 1:
                        bar_Eloss[0]->Fill(bar, Eloss);
                        bar_Eloss_rec[0]->Fill(bar, Eloss_new);
                        ToF_vs_Bar[0]->Fill(bar, ToF);
                    case 2:
                        bar_Eloss[1]->Fill(bar, Eloss);
                        bar_Eloss_rec[1]->Fill(bar, Eloss_new);
                        ToF_vs_Bar[1]->Fill(bar, ToF);
                    case 3:
                        bar_Eloss[2]->Fill(bar, Eloss);
                        bar_Eloss_rec[2]->Fill(bar, Eloss_new);
                        ToF_vs_Bar[2]->Fill(bar, ToF);
                    case 4:
                        bar_Eloss[3]->Fill(bar, Eloss);
                        bar_Eloss_rec[3]->Fill(bar, Eloss_new);
                        ToF_vs_Bar[3]->Fill(bar, ToF);
                }
            }
        }
    }            

    // Vector to store the peak coordinates
    std::vector<double> peak_plane[4];
    std::vector<double> barID_plane[4];
    std::vector<double> peak_offsets[4];

    SlicePeaks(ToF_vs_Bar[0], barID_plane[0], peak_plane[0], 200, 300, 1);
    SlicePeaks(ToF_vs_Bar[1], barID_plane[1], peak_plane[1], 200, 300, 1);
    SlicePeaks(ToF_vs_Bar[2], barID_plane[2], peak_plane[2], 200, 300, 1);
    SlicePeaks(ToF_vs_Bar[3], barID_plane[3], peak_plane[3], 200, 300, 1);

    for (int i = 0; i < 4; i++) {
        TGraph* graph = new TGraph(barID_plane[i].size(), barID_plane[i].data(), peak_plane[i].data());
        graph->SetTitle(Form("Peak Position vs Bar ID - Plane %d", i));
        graph->GetXaxis()->SetTitle("Bar ID");
        graph->GetYaxis()->SetTitle("Peak Position");
        graph->SetMarkerStyle(20);
        TCanvas* cgg = new TCanvas(Form("canvas_%d", i));
        graph->Draw("AP");
    }

    // Resize peak_offsets to match peak_plane sizes
    for (int i = 0; i < 4; i++) {
        peak_offsets[i].resize(peak_plane[i].size(), 0.0);  // resize AND initialize to 0
    }


    // Iteration 1 //////////////////////////////////////////////////
    peak_offsets[0][bar_target-1] = TOF_target - peak_plane[0][bar_target-1];

    peak_offsets[1][bar_target-2] = peak_offsets[0][bar_target-1] + peak_plane[0][bar_target-1] - peak_plane[1][bar_target-2];
    peak_offsets[1][bar_target-1] = peak_offsets[0][bar_target-1] + peak_plane[0][bar_target-1] - peak_plane[1][bar_target-1];
    
    peak_offsets[2][bar_target-2] = peak_offsets[1][bar_target-2] + peak_plane[1][bar_target-2] - peak_plane[2][bar_target-2];
    peak_offsets[2][bar_target-1] = peak_offsets[1][bar_target-2] + peak_plane[1][bar_target-2] - peak_plane[2][bar_target-1];
    peak_offsets[2][bar_target]   = peak_offsets[1][bar_target-1] + peak_plane[1][bar_target-1] - peak_plane[2][bar_target];

    peak_offsets[3][bar_target-3] = peak_offsets[2][bar_target-2] + peak_plane[2][bar_target-2] - peak_plane[3][bar_target-3];
    peak_offsets[3][bar_target-2] = peak_offsets[2][bar_target-2] + peak_plane[2][bar_target-2] - peak_plane[3][bar_target-2];
    peak_offsets[3][bar_target-1] = peak_offsets[2][bar_target-1] + peak_plane[2][bar_target-1] - peak_plane[3][bar_target-1];
    peak_offsets[3][bar_target]   = peak_offsets[2][bar_target] + peak_plane[2][bar_target]   - peak_plane[3][bar_target];

    // Intervals in which the recalibration is performed
    int lower = 0;
    int higher= 43;

    // Iteration forward //////////////////////////////////////////////////
    int i = 0;
    while (bar_target + i < higher){
        peak_offsets[0][bar_target+i]     = peak_offsets[1][bar_target+i-1] + peak_plane[1][bar_target+i-1] - peak_plane[0][bar_target+i];
        peak_offsets[1][bar_target+i+1]   = peak_offsets[2][bar_target+i] + peak_plane[2][bar_target+i]   - peak_plane[1][bar_target+i+1];
        peak_offsets[2][bar_target+1+i] = peak_offsets[3][bar_target+i]   + peak_plane[3][bar_target+i]   - peak_plane[2][bar_target+1+i];
        peak_offsets[3][bar_target+2+i] = peak_offsets[2][bar_target+1+i] + peak_plane[2][bar_target+1+i] - peak_plane[3][bar_target+2+i];
        i++;
    }

    // Iteration backward //////////////////////////////////////////////////
    int j = 0;
    while (bar_target - j - 3 > lower){
        peak_offsets[0][bar_target-j-2] = peak_offsets[1][bar_target-j-2]   + peak_plane[1][bar_target-j-2]   - peak_plane[0][bar_target-j-2];
        peak_offsets[1][bar_target-j-3] = peak_offsets[2][bar_target-j-2]   + peak_plane[2][bar_target-j-2]   - peak_plane[1][bar_target-j-3];
        peak_offsets[2][bar_target-j-4] = peak_offsets[3][bar_target-j-3] + peak_plane[3][bar_target-j-3] - peak_plane[2][bar_target-j-4];
        peak_offsets[3][bar_target-j-4] = peak_offsets[2][bar_target-j-4] + peak_plane[2][bar_target-j-4] - peak_plane[3][bar_target-j-4];
        j++;
    }

    for (int k =0; k<43; k++){
        cout << k << "   " << peak_offsets[0][k] << "   " << peak_offsets[1][k] << "   " << peak_offsets[2][k] << "   " << peak_offsets[3][k] << endl;
    }

    // Offsets implementeation ///////////////////////////////////////////////////////////////////////////////////////
    for(Long64_t e=0; e < nevent; e++){

        // Cleaning the vectors 
        hitTOFD->Clear();
        chain->GetEvent(e);

        TofdHitPerEvent   = hitTOFD->GetEntriesFast();

        hitTofd = new R3BTofdHitData*[TofdHitPerEvent];
        double totalEloss = 0.;

        for(int p = 0; p < TofdHitPerEvent; p++){

            hitTofd[p] = (R3BTofdHitData*)hitTOFD->At(p);

            int TOFD_Id  = hitTofd[p]->GetDetId();     
            int bar      = hitTofd[p]->GetBarId();   
            double Eloss = hitTofd[p]->GetEloss();
            double ToF = hitTofd[p]->GetTof();

            // Recalculation of Eloss with the new parameters
            double Eloss_new = recalib_tofd_c0[TOFD_Id-1][bar-1] + recalib_tofd_c1[TOFD_Id-1][bar-1]*Eloss + recalib_tofd_c2[TOFD_Id-1][bar-1]*Eloss*Eloss;

            // Recalculation of TOF with the new parameters
            double ToF_new = ToF + peak_offsets[TOFD_Id-1][bar-1];

            if (Eloss_new < 6.5 &&  Eloss_new > 5.5){

                switch (TOFD_Id) {
                    case 1:
                        ToF_vs_Bar_rec[0]->Fill(bar, ToF_new);
                    case 2:
                        ToF_vs_Bar_rec[1]->Fill(bar, ToF_new);
                    case 3:
                        ToF_vs_Bar_rec[2]->Fill(bar, ToF_new);
                    case 4:
                        ToF_vs_Bar_rec[3]->Fill(bar, ToF_new);
                }
            }
        }
    }  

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

    // Time of flight histograms
    TCanvas* ToF_vs_Bar1 = new TCanvas();
    ToF_vs_Bar1->cd(1);
    ToF_vs_Bar[0]->Draw("colz");

    TCanvas* ToF_vs_Bar2 = new TCanvas();
    ToF_vs_Bar2->cd(1);
    ToF_vs_Bar[1]->Draw("colz");

    TCanvas* ToF_vs_Bar3 = new TCanvas();
    ToF_vs_Bar3->cd(1);
    ToF_vs_Bar[2]->Draw("colz");

    TCanvas* ToF_vs_Bar4 = new TCanvas();
    ToF_vs_Bar4->cd(1);
    ToF_vs_Bar[3]->Draw("colz");

    // Time of flight recalibrated histograms
    TCanvas* ToF_vs_Bar1_rec = new TCanvas();
    ToF_vs_Bar1_rec->cd(1);
    ToF_vs_Bar_rec[0]->Draw("colz");

    TCanvas* ToF_vs_Bar2_rec = new TCanvas();
    ToF_vs_Bar2_rec->cd(1);
    ToF_vs_Bar_rec[1]->Draw("colz");

    TCanvas* ToF_vs_Bar3_rec = new TCanvas();
    ToF_vs_Bar3_rec->cd(1);
    ToF_vs_Bar_rec[2]->Draw("colz");

    TCanvas* ToF_vs_Bar4_rec = new TCanvas();
    ToF_vs_Bar4_rec->cd(1);
    ToF_vs_Bar_rec[3]->Draw("colz");

}
