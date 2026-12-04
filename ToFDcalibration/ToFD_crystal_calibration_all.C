// ROOT macro headers for file output and formatting
#include <fstream>
#include <iomanip>
#include <TSystemDirectory.h>
#include <TSystemFile.h>
#include <TList.h>
#include <TIterator.h>

char histname[200];
char histname_copy[200];
char fname[200];

TH1F* plane_bar[4][44];
TH1F* plane_bar_copy[4][44];

int plane_npeaks[4][44];
int plane_npeaks_copy[4][44];

Double_t* plane_peak_positions[4][44];
Double_t* plane_peak_positions_copy[4][44];
Double_t* plane_peak_positions_copy_integers[4][44];

int nbins_Q = 120;
int max_charge = 10;
int n_few = 0;

TH2F* bar_Eloss[4];

// List of directories
vector<TString> fileList;

double intercept[4][44];
double slope[4][44];

double quad_c0[4][44];
double quad_c1[4][44];
double quad_c2[4][44];

vector<int> plane_few;
vector<int> bar_few;

TH1F* plane_bar_end[4][44];
TH2F* bar_Eloss_end[4];

TH1F* plane_bar_end_rec[4][44];
TH2F* bar_Eloss_end_rec[4];

// ###########################################################################################################
// Function to reset histograms and variables
void ResetCalibrationState() {

    for (int plane = 0; plane < 4; ++plane) {

        delete bar_Eloss[plane];
        bar_Eloss[plane] = nullptr;
        delete bar_Eloss_end[plane];
        bar_Eloss_end[plane] = nullptr;
        delete bar_Eloss_end_rec[plane];
        bar_Eloss_end_rec[plane] = nullptr;

        for (int bar = 0; bar < 44; ++bar) {

            delete plane_bar[plane][bar];
            plane_bar[plane][bar] = nullptr;
            delete plane_bar_copy[plane][bar];
            plane_bar_copy[plane][bar] = nullptr;
            delete plane_bar_end[plane][bar];
            plane_bar_end[plane][bar] = nullptr;
            delete plane_bar_end_rec[plane][bar];
            plane_bar_end_rec[plane][bar] = nullptr;

            delete[] plane_peak_positions[plane][bar];
            plane_peak_positions[plane][bar] = nullptr;
            delete[] plane_peak_positions_copy[plane][bar];
            plane_peak_positions_copy[plane][bar] = nullptr;
            delete[] plane_peak_positions_copy_integers[plane][bar];
            plane_peak_positions_copy_integers[plane][bar] = nullptr;

            plane_npeaks[plane][bar] = 0;
            plane_npeaks_copy[plane][bar] = 0;
            intercept[plane][bar] = 0.0;
            slope[plane][bar] = 0.0;
            quad_c0[plane][bar] = 0.0;
            quad_c1[plane][bar] = 0.0;
            quad_c2[plane][bar] = 0.0;
        }
    }

    plane_few.clear();
    bar_few.clear();
    n_few = 0;
    nbins_Q = 120;
    max_charge = 10;
    histname[0] = '\0';
    histname_copy[0] = '\0';
    fname[0] = '\0';
}

// ###########################################################################################################
// Function to store the recalibration parameters 
void WriteCalibrationMatrix(const char* fileName, double values[4][44]) {
    std::ofstream out(fileName);
    if (!out.is_open()) {
        std::cout << "Failed to open " << fileName << " for writing" << std::endl;
        return;
    }

    out << std::setprecision(12);
    for (int a = 0; a < 4; ++a) {
        for (int b = 0; b < 44; ++b) {
            out << values[a][b];
            if (b < 43) {
                out << ' ';
            }
        }
        out << '\n';
    }

    std::cout << "Wrote " << fileName << std::endl;
}


// ###########################################################################################################
// Recalibration function
void ToFD_crystal_calibration(const char* rootfile, const char* run_number) {

    gROOT->SetBatch(kTRUE);  // Disable canvas display
    
    // Resets all variables
    ResetCalibrationState();

    /////////////////////////////////////////////////////////////////////////////////////////
    // Load the root file 
    TChain* chain = new TChain("evt");
    snprintf(fname, sizeof(fname), "%s", rootfile);

    chain->Reset();
    chain->Add(fname); 
    // Load the branches with data as TClonesArrays 

	R3BEventHeader* header = new R3BEventHeader;    
    TBranch* branchData = chain->GetBranch("EventHeader.");
    branchData->SetAddress(&header);    

	TClonesArray*  hitTOFD = new TClonesArray("R3BTofdHitData",5);
	TBranch *branchHitTOFD = chain->GetBranch("TofdHit");
	branchHitTOFD->SetAddress(&hitTOFD);
	Long64_t TofdHitPerEvent = 0;  	

    Long64_t nevent = chain->GetEntries();
	cout << "Number of events in " << fname << " : " << nevent << endl;

    /////////////////////////////////////////////////////////////////////////////////////////
    // Setting titles 

    bar_Eloss[0] = new TH2F("Eloss plane 1", "Eloss plane 1", 44, 0, 45, nbins_Q, 0, max_charge);
    bar_Eloss[1] = new TH2F("Eloss plane 2", "Eloss plane 2", 44, 0, 45, nbins_Q, 0, max_charge);
    bar_Eloss[2] = new TH2F("Eloss plane 3", "Eloss plane 3", 44, 0, 45, nbins_Q, 0, max_charge);
    bar_Eloss[3] = new TH2F("Eloss plane 4", "Eloss plane 4", 44, 0, 45, nbins_Q, 0, max_charge);

    for(int a=0; a<4; a++) {
        bar_Eloss[a]->SetDirectory(nullptr);
        for(int b=0; b<44; b++) {

            sprintf(histname,"ToFD Plane: %i Bar: %i", a+1, b+1);
            plane_bar[a][b] = new TH1F(histname, histname, nbins_Q, 0, max_charge);
            plane_bar[a][b]->SetDirectory(nullptr);
            plane_bar[a][b]->GetXaxis()->SetTitle("Q");
            plane_bar[a][b]->GetYaxis()->SetTitle("Counts"); 
        }

        bar_Eloss[a]->GetXaxis()->SetTitle("Bar ID");
        bar_Eloss[a]->GetYaxis()->SetTitle("Q"); 
    }   

    /////////////////////////////////////////////////////////////////////////////////////////
    // Getting the data and filling the histograms

	for(Long64_t e=0; e<nevent; e++){  

	    hitTOFD->Clear();
	    chain->GetEvent(e);
	    TofdHitPerEvent = hitTOFD->GetEntriesFast();

        if( TofdHitPerEvent > 0 ){

            for(int p = 0; p < TofdHitPerEvent; p++){

                R3BTofdHitData* hitTofd = (R3BTofdHitData*)hitTOFD->At(p);
                
                int TOFD_Id = hitTofd->GetDetId();
                double Eloss = hitTofd->GetEloss();
                double TOFD_X = hitTofd->GetX();
                double TOFD_Y = hitTofd->GetY();
                int bar = hitTofd->GetBarId();

                if (Eloss >= 0.6 && Eloss < 6.7){
            
                    plane_bar[TOFD_Id-1][bar-1]->Fill(Eloss); 

                    switch (TOFD_Id) {
                        case 1:
                            bar_Eloss[0]->Fill(bar, Eloss);
                        case 2:
                            bar_Eloss[1]->Fill(bar, Eloss);       
                        case 3:
                            bar_Eloss[2]->Fill(bar, Eloss);  
                        case 4:
                            bar_Eloss[3]->Fill(bar, Eloss);  
                    }
                }
            }
        }
    }
    
    /////////////////////////////////////////////////////////////////////////////////////////
    // Finding peaks of original data

    for(int a=0; a<4; a++) {
        for(int b=0; b<44; b++) {

            TSpectrum spectrum;
            spectrum.Search(plane_bar[a][b]);

            int npeaks = spectrum.GetNPeaks();
            Double_t* xpos = spectrum.GetPositionX();
            sort(xpos, xpos + npeaks);

            plane_npeaks[a][b] = npeaks;

            if (plane_peak_positions[a][b]) delete[] plane_peak_positions[a][b];
            plane_peak_positions[a][b] = new Double_t[npeaks];

            for (int i = 0; i < npeaks; ++i) {
                plane_peak_positions[a][b][i] = xpos[i];
            }
        }
    }   

    /////////////////////////////////////////////////////////////////////////////////////////
    // Finding peaks of convoluted  

    // Convolution function
    TF1 ideal_spec("f6", "[0]*exp(-0.5*((x-1)/0.26)^2) + [1]*exp(-0.5*((x-2)/0.26)^2) + [2]*exp(-0.5*((x-3)/0.26)^2) + [3]*exp(-0.5*((x-4)/0.26)^2) + [4]*exp(-0.5*((x-5)/0.26)^2) + [5]*exp(-0.5*((x-6)/0.26)^2)", 0, 7);
    ideal_spec.SetParameters(0.5, 0.7, 1, 1, 0.8, 0.5);

    // Number of convolutions
    int n_conv = 0;

    for(int a=0; a<4; a++) {
        for(int b=0; b<44; b++) {

            // Creates a copy
            sprintf(histname_copy,"Copy of ToFD Plane: %i Bar: %i copy", a+1, b+1);
            plane_bar_copy[a][b] = new TH1F(histname_copy, histname_copy, nbins_Q, 0, max_charge);
            plane_bar_copy[a][b]->SetDirectory(nullptr);

            // Copies all entries
            for (int bin = 1; bin <= plane_bar[a][b]->GetNbinsX(); ++bin) {
                double content = plane_bar[a][b]->GetBinContent(bin);
                double error = plane_bar[a][b]->GetBinError(bin);
                plane_bar_copy[a][b]->SetBinContent(bin, content);
            }

            // Convolutes the original histogram
            for (int i=0; i < n_conv; i++) {
                plane_bar_copy[a][b]->Multiply(&ideal_spec);
                double max_bin = plane_bar_copy[a][b]->GetMaximum();
                plane_bar_copy[a][b]->Scale(1.0 / max_bin);
            }

            // Peak finding
            TSpectrum spectrum;
            spectrum.Search(plane_bar_copy[a][b]);

            int npeaks = spectrum.GetNPeaks();
            Double_t* xpos = spectrum.GetPositionX();
            sort(xpos, xpos + npeaks);

            plane_npeaks_copy[a][b] = npeaks;
            plane_peak_positions_copy[a][b] = npeaks > 0 ? new Double_t[npeaks] : nullptr;
            for (int i = 0; i < npeaks; ++i) {
                plane_peak_positions_copy[a][b][i] = xpos[i];
            }
        }
    }   

    /////////////////////////////////////////////////////////////////////////////////////////
    // Finding discrepancies 

    int total_discr = 0;

    for(int a=0; a<4; a++) {
        for(int b=0; b<44; b++) {

            if (plane_npeaks[a][b]!= plane_npeaks_copy[a][b]){
                cout << "Different number of peaks at plane " << a+1 << " bar " << b+1 << "\n";
                total_discr++;
            }
        }
    }
    
    cout << "Total amount of discrepancies: " << total_discr << "\n";

    /////////////////////////////////////////////////////////////////////////////////////////
    // Partial calibration with the non-discrepant peaks

    for(int a=0; a<4; a++) {
        for(int b=0; b<44; b++) {

            plane_peak_positions_copy_integers[a][b] = new Double_t[plane_npeaks_copy[a][b]];

            // No discrepancy between the number of peaks of the original and convoluted
            if (plane_npeaks[a][b] == plane_npeaks_copy[a][b]){

                // Integer values of the convoluted peaks
                for (int i = 0; i < plane_npeaks_copy[a][b]; ++i) {
                    plane_peak_positions_copy_integers[a][b][i] = static_cast<Double_t>(std::round(plane_peak_positions_copy[a][b][i]));
                }

                 /////////////////////////////////////////////////////////////////////////////////////////
                // Check if peaks are repeated or missassigned

                int missasigned = 0;
                int repeated = 0;

                for (int i = 0; i < plane_npeaks[a][b]; ++i) {
                    if ((plane_peak_positions[a][b][i] - plane_peak_positions_copy_integers[a][b][i]) > 1.0) {
                        cout << "Missasignment at plane " << a+1 << " bar " << b+1 << "\n";
                        missasigned = 1;
                    }
                }

                for (int i = 0; i < plane_npeaks_copy[a][b]; ++i) {
                    for (int j = i + 1; j < plane_npeaks_copy[a][b]; ++j) {
                        if (plane_peak_positions_copy_integers[a][b][i] == plane_peak_positions_copy_integers[a][b][j]) {
                            cout << "Repeated value " << plane_peak_positions_copy_integers[a][b][i] << " at plane " << a+1 << " bar " << b+1 << " entry " << plane_peak_positions_copy_integers[a][b][i] << endl;
                            repeated=1;
                        }
                    }
                }

                if (plane_npeaks_copy[a][b] < 3){
                    cout << "Too few points at plane " << a+1 << " bar " << b+1 << ", only  " << plane_npeaks_copy[a][b] << endl;
                    plane_few.push_back(a);
                    bar_few.push_back(b);
                    n_few++;
                }

                /////////////////////////////////////////////////////////////////////////////////////////
                if (missasigned == 0 && repeated == 0 && plane_npeaks_copy[a][b]>=3){
                    // Points to fit original peak position to 
                    TGraph graph(plane_npeaks[a][b], plane_peak_positions[a][b], plane_peak_positions_copy_integers[a][b]);

                    // Linear fit
                    graph.Fit("pol1", "Q");
                    TF1* fit = graph.GetFunction("pol1");
                    intercept[a][b] = fit->GetParameter(0); 
                    slope[a][b]     = fit->GetParameter(1); 

                    // Quadratic fit
                    graph.Fit("pol2", "Q");
                    TF1* fit2 = graph.GetFunction("pol2");
                    quad_c0[a][b] = fit2->GetParameter(0);
                    quad_c1[a][b] = fit2->GetParameter(1);
                    quad_c2[a][b] = fit2->GetParameter(2);
                }               
                else{
                    quad_c0[a][b] = 0.000;
                    quad_c1[a][b] = 0.000;
                    quad_c2[a][b] = 0.000;
                }   
            }      
        }
    }

    /////////////////////////////////////////////////////////////////////////////////////////
    // Manual calibration of too few peaks

    cout << "Too few peaks detected at: " << n_few << endl;
    int npeaks_log;

    for (int i = 0; i < plane_few.size(); ++i) {

        int a = plane_few[i];
        int b = bar_few[i];

        for (int bin = 1; bin <= plane_bar[a][b]->GetNbinsX(); ++bin) {

            // Logarithmic scale to get more peaks
            double content = plane_bar[a][b]->GetBinContent(bin);
            plane_bar[a][b]->SetBinContent(bin, log(1 + content));

            TSpectrum spectrum;
            spectrum.Search(plane_bar[a][b]);

            int npeaks = spectrum.GetNPeaks();
            Double_t* xpos = spectrum.GetPositionX();
            sort(xpos, xpos + npeaks);
            npeaks_log = npeaks;

            // Overwrite of the data
            plane_npeaks[a][b] = npeaks;
            plane_npeaks_copy[a][b] = npeaks;

            // Allocate new arrays and copy peak positions
            if (plane_peak_positions[a][b]) delete[] plane_peak_positions[a][b];
            if (plane_peak_positions_copy[a][b]) delete[] plane_peak_positions_copy[a][b];

            plane_peak_positions[a][b] = new Double_t[npeaks];
            plane_peak_positions_copy[a][b] = new Double_t[npeaks];

            for (int i = 0; i < npeaks; ++i) {
                plane_peak_positions[a][b][i] = xpos[i];
                plane_peak_positions_copy[a][b][i] = xpos[i];
            }

        }

        //cout << "PEAKS AFTER LOG " << npeaks_log << " in  plane" << a+1 << " bar " << b+1 << endl;

        if (plane_peak_positions_copy_integers[a][b]){
            delete[] plane_peak_positions_copy_integers[a][b];
        }

        plane_peak_positions_copy_integers[a][b] = new Double_t[plane_npeaks[a][b]];

        for (int i = 0; i < plane_npeaks[a][b]; ++i) {
            plane_peak_positions_copy_integers[a][b][i] = static_cast<Double_t>(std::round(plane_peak_positions[a][b][i]));
        }

        /////////////////////////////////////////////////////////////////////////////////////////
        // Prints of peaks of original, convoluted and ideal
        cout << "Plane " << a+1 << " bar " << b+1 << "," << " number of peaks scaled: " << plane_npeaks_copy[a][b] << " number of original peaks: " << plane_npeaks[a][b] << "\n";

        for (int i = 0; i < plane_npeaks[a][b]; ++i) {
            cout << plane_peak_positions[a][b][i] << "  ";
        }
        cout << "\n";

        for (int i = 0; i < plane_npeaks_copy[a][b]; ++i) {
            cout << plane_peak_positions_copy[a][b][i] << "  ";
        }
        cout << "\n";

        for (int i = 0; i < plane_npeaks_copy[a][b]; ++i) {
            cout << plane_peak_positions_copy_integers[a][b][i] << "  ";
        }
        cout << "\n";
        cout << "\n";

        TGraph graph(plane_npeaks[a][b], plane_peak_positions[a][b], plane_peak_positions_copy_integers[a][b]);

        // Quadratic fit
        graph.Fit("pol2", "Q");
        TF1* fit2 = graph.GetFunction("pol2");
        quad_c0[a][b] = fit2->GetParameter(0);
        quad_c1[a][b] = fit2->GetParameter(1);
        quad_c2[a][b] = fit2->GetParameter(2);        
    }

    /////////////////////////////////////////////////////////////////////////////////////////

    // Saving the parameters
    TString runFolder = run_number;
    gSystem->mkdir(runFolder, kTRUE);

    TString paramDir = TString(run_number) + "/";
    WriteCalibrationMatrix((paramDir + "quad_c0.txt").Data(), quad_c0);
    WriteCalibrationMatrix((paramDir + "quad_c1.txt").Data(), quad_c1);
    WriteCalibrationMatrix((paramDir + "quad_c2.txt").Data(), quad_c2);

    /////////////////////////////////////////////////////////////////////////////////////////
    // Setting titles 

    nbins_Q = 2000;

    for(int a=0; a<4; a++) {
        for(int b=0; b<44; b++) {

            // Use unique histogram names for each instance

            sprintf(histname,"ToFD Plane not calibrated : %i Bar: %i [end]", a+1, b+1);
            if (plane_bar_end[a][b]) delete plane_bar_end[a][b];
            plane_bar_end[a][b] = new TH1F(histname, histname, nbins_Q, 0, max_charge);
            plane_bar_end[a][b]->SetDirectory(nullptr);
            plane_bar_end[a][b]->GetXaxis()->SetTitle("Q");
            plane_bar_end[a][b]->GetYaxis()->SetTitle("Counts");

            sprintf(histname,"ToFD Plane recalibrated : %i Bar: %i [end]", a+1, b+1);
            if (plane_bar_end_rec[a][b]) delete plane_bar_end_rec[a][b];
            plane_bar_end_rec[a][b] = new TH1F(histname, histname, nbins_Q, 0, max_charge);
            plane_bar_end_rec[a][b]->SetDirectory(nullptr);
            plane_bar_end_rec[a][b]->GetXaxis()->SetTitle("Q");
            plane_bar_end_rec[a][b]->GetYaxis()->SetTitle("Counts");
        }

        char eloss_name[100];

        sprintf(eloss_name,"Eloss plane %d not calibrated ",a+1);

        if (bar_Eloss_end[a]){
            delete bar_Eloss_end[a];
        }

        bar_Eloss_end[a] = new TH2F(eloss_name, eloss_name, 44, 0, 45, nbins_Q, 0, max_charge);
        bar_Eloss_end[a]->SetDirectory(nullptr);
        bar_Eloss_end[a]->GetXaxis()->SetTitle("Bar ID");
        bar_Eloss_end[a]->GetYaxis()->SetTitle("Q");

        sprintf(eloss_name,"Eloss plane %d recalibrated ",a+1);

        if (bar_Eloss_end_rec[a]){
            delete bar_Eloss_end_rec[a];
        }

        bar_Eloss_end_rec[a] = new TH2F(eloss_name, eloss_name, 44, 0, 45, nbins_Q, 0, max_charge);
        bar_Eloss_end_rec[a]->SetDirectory(nullptr);
        bar_Eloss_end_rec[a]->GetXaxis()->SetTitle("Bar ID");
        bar_Eloss_end_rec[a]->GetYaxis()->SetTitle("Q");
    }

    /////////////////////////////////////////////////////////////////////////////////////////

    for(Long64_t e=0; e<nevent; e++){  

        hitTOFD->Clear();
        chain->GetEvent(e);
        TofdHitPerEvent = hitTOFD->GetEntriesFast();

        if( TofdHitPerEvent > 0 ){

            for(int p = 0; p < TofdHitPerEvent; p++){

                R3BTofdHitData* hitTofd = (R3BTofdHitData*)hitTOFD->At(p);
                int TOFD_Id = hitTofd->GetDetId();
                double Eloss = hitTofd->GetEloss();
                double TOFD_X = hitTofd->GetX();
                double TOFD_Y = hitTofd->GetY();
                int bar = hitTofd->GetBarId();

                plane_bar_end[TOFD_Id-1][bar-1]->Fill(Eloss); 

                switch (TOFD_Id) {
                    case 1:
                        bar_Eloss_end[0]->Fill(bar, Eloss);
                    case 2:
                        bar_Eloss_end[1]->Fill(bar, Eloss);       
                    case 3:
                        bar_Eloss_end[2]->Fill(bar, Eloss);  
                    case 4:
                        bar_Eloss_end[3]->Fill(bar, Eloss);  
                }
            }
        }
    }


    /////////////////////////////////////////////////////////////////////////////////////////
    // Recalibration 
    for(int a=0; a<4; a++) {
        for(int b=0; b<44; b++) {
            if (plane_bar_end[a][b] && plane_bar_end_rec[a][b]) {
                for (int bin = 1; bin <= plane_bar_end[a][b]->GetNbinsX(); ++bin) {

                    double x_bin = plane_bar_end[a][b]->GetBinCenter(bin);
                    double x_new = quad_c0[a][b] + quad_c1[a][b]*x_bin + quad_c2[a][b]*x_bin*x_bin;
                    double content = plane_bar_end[a][b]->GetBinContent(bin);

                    plane_bar_end_rec[a][b]->Fill(x_new, content);
                    plane_bar_end_rec[a][b]->SetBinError(bin, 0.0);

                }
            }
        }
    } 

    for (int plane = 0; plane <= 3; ++plane) {
        for (int bar = 1; bar <= 44; ++bar) {
            for (int qbin = 1; qbin <= nbins_Q; ++qbin) {

                double content = bar_Eloss_end[plane]->GetBinContent(bar, qbin);
                double Q = bar_Eloss_end[plane]->GetYaxis()->GetBinCenter(qbin);
                int a = plane;
                int b = bar - 1;
                double Q_new = quad_c0[a][b] + quad_c1[a][b]*Q + quad_c2[a][b]*Q*Q;

                if (quad_c0[a][b] != 0 && quad_c1[a][b] != 0 && quad_c2[a][b] != 0){
                    bar_Eloss_end_rec[plane]->Fill(bar, Q_new, content);
                } 
            }
        }
    }

    /////////////////////////////////////////////////////////////////////////////////////////
    // Original histograms
    // TCanvas* c_bar_Eloss0_end = new TCanvas();
    // c_bar_Eloss0_end->cd(1);
    // gPad->SetLogz();
    // bar_Eloss_end[0]->Draw("colz");

    // TCanvas* c_bar_Eloss1_end = new TCanvas();
    // c_bar_Eloss1_end->cd(1);
    // gPad->SetLogz();
    // bar_Eloss_end[1]->Draw("colz");

    // TCanvas* c_bar_Eloss2_end = new TCanvas();
    // c_bar_Eloss2_end->cd(1);
    // gPad->SetLogz();
    // bar_Eloss_end[2]->Draw("colz");

    // TCanvas* c_bar_Eloss3_end = new TCanvas();
    // c_bar_Eloss3_end->cd(1);
    // gPad->SetLogz();
    // bar_Eloss_end[3]->Draw("colz");


    // // Recalibrated again histograms
    // TCanvas* c_bar_Eloss_rec0_end = new TCanvas();
    // c_bar_Eloss_rec0_end->cd(1);
    // gPad->SetLogz();
    // bar_Eloss_end_rec[0]->Draw("colz");

    // TCanvas* c_bar_Eloss_rec1_end = new TCanvas();
    // c_bar_Eloss_rec1_end->cd(1);
    // gPad->SetLogz();
    // bar_Eloss_end_rec[1]->Draw("colz");

    // TCanvas* c_bar_Eloss_rec2_end = new TCanvas();
    // c_bar_Eloss_rec2_end->cd(1);
    // gPad->SetLogz();
    // bar_Eloss_end_rec[2]->Draw("colz");

    // TCanvas* c_bar_Eloss_rec3_end = new TCanvas();
    // c_bar_Eloss_rec3_end->cd(1);
    // gPad->SetLogz();
    // bar_Eloss_end_rec[3]->Draw("colz");

    TH1D* projY = bar_Eloss_end[0]->ProjectionY();
    TH1D* projY_rec = bar_Eloss_end_rec[0]->ProjectionY();
    projY->SetDirectory(nullptr);
    projY_rec->SetDirectory(nullptr);
    // TCanvas* c_projY_compare = new TCanvas();
    // c_projY_compare->cd(1);
    projY->SetLineColor(kBlue);
    projY->SetLineWidth(2);
    // projY->Draw();
    projY_rec->SetLineColor(kRed);
    projY_rec->SetLineWidth(2);

    // // Remove error bars for the recalibrated histogram
    projY_rec->SetMarkerSize(0);
    projY_rec->SetFillStyle(0);
    // projY_rec->Draw("HIST SAME");
    TLegend legend(0.7,0.7,0.9,0.9);
    legend.AddEntry(projY,"Not calibrated","l");
    legend.AddEntry(projY_rec,"Recalibrated","l");
    // legend->Draw();


    // Create rootfile 
    TString outputName = runFolder + "/" + runFolder + "_ToFD_histograms.root";
    TFile outputFile(outputName.Data(), "UPDATE");

    // Create folder to store parameters and root file
    TDirectory* runDir = outputFile.GetDirectory(run_number);
    if (!runDir) {
        runDir = outputFile.mkdir(run_number);
    }
    runDir->cd();

    bar_Eloss_end[0]->Write("", TObject::kOverwrite);
    bar_Eloss_end[1]->Write("", TObject::kOverwrite);
    bar_Eloss_end[2]->Write("", TObject::kOverwrite);
    bar_Eloss_end[3]->Write("", TObject::kOverwrite);
    bar_Eloss_end_rec[0]->Write("", TObject::kOverwrite);
    bar_Eloss_end_rec[1]->Write("", TObject::kOverwrite);
    bar_Eloss_end_rec[2]->Write("", TObject::kOverwrite);
    bar_Eloss_end_rec[3]->Write("", TObject::kOverwrite);
    projY->Write("", TObject::kOverwrite);
    projY_rec->Write("", TObject::kOverwrite);

    outputFile.Close();
    delete projY;
    delete projY_rec;

    chain->ResetBranchAddresses();
    delete hitTOFD;
    delete header;
    delete chain;
}

// ###########################################################################################################
// Function to write parameters run by run
void ToFD_crystal_calibration_all(){

    for (int i = 126; i<=327; i++){

        TString runNumber = "0"+TString::Format("%d", i);
        TString path = "../MDF/main" + runNumber + "_0001_unpacked_los.root";

        TFile* file = TFile::Open(path);
        if (file == NULL || file->IsZombie()) {
            continue;
        }
    
        cout << "File being analyzed: " << path << "   " << runNumber << endl;
        ToFD_crystal_calibration(path.Data(), runNumber.Data());
    }

}