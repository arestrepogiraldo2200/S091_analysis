/////////////////////////////////////////////////////////////////////////////////////////
// Definitions of strings and histograms 
char fname1[200], fname2[200], fname3[200], fname4[200], fname5[200], fname6[200], fname7[200], fname8[200], fname9[200], fname10[200], fname11[200], fname12[200], fname13[200], fname14[200], fname15[200], fname16[200], fname17[200], fname18[200], fname19[200], fname20[200], fname21[200], fname22[200], fname23[200], fname24[200], fname25[200], fname26[200], fname27[200];
char histname[200];
int tpat;

TH1D* h_LOSQ;
TH2D* h_LOSBeam;
TH1D* h_TOFDQ[4];
TH2D* h_TOFDCC;
TH2D* h_CALIFA;
TH1D* h_CALIFAE;
TH2D* h_CALIFAECORR;

TH1D* h_CALIFAA;
TH2D* h_CALIFATHETA;
TH1D* h_CALIFATHETASUM;
TH2D* h_CALIFAPHI;

vector<double> Eloss1;
vector<double> Eloss2;

vector<double> CalifaR;
vector<double> CalifaL;

void analysis_angular_correlations(){

    /////////////////////////////////////////////////////////////////////////////////////////
    // Set histograms canvas and axis titles here

    h_LOSQ = new TH1D("LOSQ", "LOS Q", 100,0,100);
    h_LOSQ->GetXaxis()->SetTitle("LOS Q");
    h_LOSQ->GetYaxis()->SetTitle("Counts");
    
    h_LOSBeam = new TH2D("LOSBeam", "LOS Beam", 100,-5,5,100,-5,5);
    h_LOSBeam->GetXaxis()->SetTitle("LOS X");
    h_LOSBeam->GetYaxis()->SetTitle("LOS Yy");  

    for(int a=0; a<4; a++) {
        sprintf(histname,"TOFD Plane %i - Q",a+1);
        h_TOFDQ[a] = new TH1D(histname,histname,70,0,7);
        h_TOFDQ[a]->GetXaxis()->SetTitle("Q");
        h_TOFDQ[a]->GetYaxis()->SetTitle("Counts"); 
    }     

    h_TOFDCC = new TH2D("Charge correlation","Charge correlation",100,0,7,100,0,7);
    h_TOFDCC->GetXaxis()->SetTitle("TODF Eloss plane 1");
    h_TOFDCC->GetYaxis()->SetTitle("TOFD Eloss plane 2");  

    h_CALIFAE = new TH1D("Energy","Energy",1000,0,900);
    h_CALIFAE->GetXaxis()->SetTitle("Energy");

    h_CALIFAA = new TH1D("Azimutal angle","Azimutal angle",100,-4,4);
    h_CALIFAA->GetXaxis()->SetTitle("Polar angle");

    h_CALIFATHETA = new TH2D("Angular correlation","Angular correlation",100,0,2,100,0,2);
    h_CALIFATHETA->GetXaxis()->SetTitle("Angle 1");
    h_CALIFATHETA->GetYaxis()->SetTitle("Angle 2");

    h_CALIFAPHI = new TH2D("Azimutal angular correlation","Azimutal angular correlation",100,-3.2,3.2,100,-3.2,3.2);
    h_CALIFAPHI->GetXaxis()->SetTitle("Angle 1");
    h_CALIFAPHI->GetYaxis()->SetTitle("Angle 2");

    h_CALIFAECORR = new TH2D("Energy correlations","Energy correlations",1000,0,900,1000,0,900);
    h_CALIFAECORR->GetXaxis()->SetTitle("Energy 1");
    h_CALIFAECORR->GetYaxis()->SetTitle("Energy 2");

    h_CALIFATHETASUM = new TH1D("Opening angle","Opening angle",100,0,2);
    h_CALIFATHETASUM->GetXaxis()->SetTitle("Opening angle");

    /////////////////////////////////////////////////////////////////////////////////////////
    // Load the root file 

    // TChain* chain = new TChain("evt");   // ??? Not sure why is this needed
    // sprintf(fname, "./main0252_0001_unpacked_califa_ToFD_LOS.root");
    // //sprintf(fname, "./main0252_0001_unpacked_025_final.root");
    // //sprintf(fname, "./sim.root");

    // chain->Reset();
    // chain->Add(fname); 


 /////////////////////////////////////////////////////////////////////////////////////////
    // Load the root file 

    TChain* chain = new TChain("evt"); 

    //sprintf(fname1,"./merged_MDF_runs.root"); 
    // sprintf(fname1,"./merged_MDF_runs_v3.root");
    // sprintf(fname1,"./main0280_0001_unpacked_NEW_TOFD.root");

    // 12C secondary
    sprintf(fname1,"../MDF/main0274_0001_unpacked_los.root");
    sprintf(fname2,"../MDF/main0275_0001_unpacked_los.root");
    sprintf(fname3,"../MDF/main0276_0001_unpacked_los.root");
    sprintf(fname4,"../MDF/main0277_0001_unpacked_los.root");
    sprintf(fname5,"../MDF/main0278_0001_unpacked_los.root");
    sprintf(fname6,"../MDF/main0279_0001_unpacked_los.root");
    sprintf(fname7,"../MDF/main0280_0001_unpacked_los.root");
    sprintf(fname8,"../MDF/main0281_0001_unpacked_los.root");
    sprintf(fname9,"../MDF/main0282_0001_unpacked_los.root");
    sprintf(fname10,"../MDF/main0283_0001_unpacked_los.root");
    sprintf(fname11,"../MDF/main0284_0001_unpacked_los.root");
    sprintf(fname12,"../MDF/main0285_0001_unpacked_los.root");
    sprintf(fname13,"../MDF/main0286_0001_unpacked_los.root");


    chain->Reset();
    chain->Add(fname1); 
    chain->Add(fname2); 
    chain->Add(fname3); 
    chain->Add(fname4); 
    chain->Add(fname5); 
    chain->Add(fname6); 
    chain->Add(fname7); 
    chain->Add(fname8); 
    chain->Add(fname9); 
    chain->Add(fname10); 
    chain->Add(fname11); 
    chain->Add(fname12); 
    chain->Add(fname13); 
    

    /////////////////////////////////////////////////////////////////////////////////////////
    // Load the branches with data as TClonesArrays 

	// R3BEventHeader* header = new R3BEventHeader;    
    // TBranch* branchData = chain->GetBranch("EventHeader.");
    // branchData->SetAddress(&header);    

    // Load the branches with data as TClonesArrays 
	R3BEventHeader* header = new R3BEventHeader;    
    chain->SetBranchAddress("EventHeader.", &header);

    TClonesArray*  hitLOS = new TClonesArray("R3BLosHitData",5); 
	R3BLosHitData** hitLos;            
    chain->SetBranchAddress("LosHit", &hitLOS);                        
	Long64_t LosHitPerEvent = 0;  

	TClonesArray* hitTOFD = new TClonesArray("R3BTofdHitData",5);
	R3BTofdHitData** hitTofd;
	chain->SetBranchAddress("TofdHit", &hitTOFD);
	Long64_t TofdHitPerEvent = 0;  	


    TClonesArray* hitCALIFA = new TClonesArray("R3BCalifaClusterData",5);
	R3BCalifaClusterData** clusterCalifa;
	chain->SetBranchAddress("CalifaClusterData", &hitCALIFA);
	Long64_t CalifaHitPerEvent = 0;  


    /////////////////////////////////////////////////////////////////////////////////////////
	
	Long64_t nevent = chain->GetEntries();
	cout << "Number of events in the tree: " << nevent << endl;

	for(Long64_t e=0; e<nevent; e++)
	{   
    
	    hitLOS->Clear();
	    hitTOFD->Clear();
        hitCALIFA->Clear();
	    chain->GetEvent(e);
	    
        // Entries of LOS and TOFD per event in the chain of trees
        // tpat            = header->GetTpat();
	    LosHitPerEvent  = hitLOS->GetEntriesFast();
	    TofdHitPerEvent = hitTOFD->GetEntriesFast();
        CalifaHitPerEvent = hitCALIFA->GetEntriesFast();
        // cout << CalifaHitPerEvent << "\n";

        // if ((tpat & 8) == 8){

        /////////////////////////////////////////////////////////////////////////////////////////

        if(LosHitPerEvent==1){                                     // If there are hits in event 

            /////////////////////////////////////////////////////////////////////////////////////////

            bool b_tofdq5 = false;

            if( TofdHitPerEvent>0 ){

                hitTofd = new R3BTofdHitData*[TofdHitPerEvent];
                
                for(int p = 0; p < TofdHitPerEvent; p++){

                    hitTofd[p] =(R3BTofdHitData*)hitTOFD->At(p);
                    
                    int TOFD_Id = hitTofd[p]->GetDetId();
                    double Eloss = hitTofd[p]->GetEloss();
                    double TOFD_X = hitTofd[p]->GetX();
                    double TOFD_Y = hitTofd[p]->GetY();
                    int bar = hitTofd[p]->GetBarId();
                    
                    ///////////////////////////////////////////
                    // Charge correlation
                    if (TOFD_Id == 1) Eloss1.push_back(Eloss);
                    if (TOFD_Id == 3) Eloss2.push_back(Eloss);
                    ///////////////////////////////////////////

                    if(Eloss<5.5 && Eloss>4.8) {
                        b_tofdq5=true;
                        h_TOFDQ[TOFD_Id - 1]->Fill(Eloss);
                    }
                }

                if(TofdHitPerEvent) delete[] hitTofd;
            }

            /////////////////////////////////////////////////////////////////////////////////////////

            if(b_tofdq5==true){

                if( CalifaHitPerEvent == 2 ){

                    clusterCalifa = new R3BCalifaClusterData*[CalifaHitPerEvent];
                    double thetasum = 0;

                    for(int p = 0; p < CalifaHitPerEvent; p++){

                        clusterCalifa[p] = (R3BCalifaClusterData*)hitCALIFA->At(p);
                        double E     = clusterCalifa[p]->GetEnergy();
                        double theta = clusterCalifa[p]->GetTheta();
                        double phi   = clusterCalifa[p]->GetPhi();

                        if ( E > 20000 ){
                            thetasum += theta;
                        } 
                    }

                    //h_CALIFATHETASUM->Fill(thetasum);

                }
            } 

            /////////////////////////////////////////////////////////////////////////////////////////

            bool califaL=false;
            bool califaR=false;
            double thetaTL, thetaTR, phiTR, phiTL, EL, ER;

            if(b_tofdq5==true){

                double phi1 = 0., phi2 =0., theta1=0., theta2=0.;

                if( CalifaHitPerEvent == 3 ){

                    clusterCalifa = new R3BCalifaClusterData*[CalifaHitPerEvent];

                    double thetasum_plane = 0;

                    for(int p = 0; p < CalifaHitPerEvent; p++){

                        clusterCalifa[p] =(R3BCalifaClusterData*)hitCALIFA->At(p);

                        double E = clusterCalifa[p]->GetEnergy();
                        double theta = clusterCalifa[p]->GetTheta();
                        double phi = clusterCalifa[p]->GetPhi();

                        if(p==0){
                            phi1 = phi;
                            theta1 = theta; 
                        }
                        if(p==1){
                            phi2 = phi;
                            theta2 = theta;
                        }

                        if ( E > 20000 ){
                            
                            h_CALIFAA->Fill(phi);

                            // cout << "Enterd energy conditional" << "\n";


                            if ( (phi < 1.5 && phi > -1.5) && califaL == false){

                                // cout << "Enterd phi left conditional" << "\n";

                                califaL = true;
                                thetaTL = theta;
                                thetasum_plane += thetaTL;
                                phiTL = phi;
                                EL = E;

                                if (califaR == true && califaL == true){
                                    if (  abs(phiTL) + abs(phiTR) - 3.1415926535 < 0.2) {
                                        //h_CALIFATHETA->Fill(thetaTL,thetaTR);
                                        //h_CALIFAPHI->Fill(phiTL,phiTR);
                                        h_CALIFATHETASUM->Fill(thetasum_plane);
                                        //cout << "Energies: " << EL << ER << endl ;
                                        h_CALIFAECORR->Fill(EL,ER);
                                        h_CALIFAE->Fill(EL+ER);
                                    }
                                    califaL = false;
                                    califaR = false;
                                    thetaTL = 0;
                                    thetaTR = 0;
                                }
                                continue;
                            }

                            if ( (phi>1.5 || phi<-1.5) && califaR == false) { 
                                
                                // cout << "Enterd phi right conditional" << "\n";
                                
                                califaR = true;
                                thetaTR = theta;
                                thetasum_plane += thetaTR;
                                phiTR = phi;
                                ER = E;

                                if (califaR == true && califaL == true){
                                    if (  abs(phiTL) + abs(phiTR) - 3.1415926535 < 0.2) {
                                        //h_CALIFATHETA->Fill(thetaTL,thetaTR);
                                        //h_CALIFAPHI->Fill(phiTL,phiTR);
                                        h_CALIFATHETASUM->Fill(thetasum_plane);
                                        h_CALIFAECORR->Fill(EL,ER);
                                        h_CALIFAE->Fill(EL+ER);
                                    }
                                    califaL = false;
                                    califaR = false;
                                    thetaTL = 0;
                                    thetaTR = 0;
                                }
                                continue;
                            }

                            if ((califaR == true && califaL == false) || (califaR == false && califaL == true)){
                                // cout << "Cleaned" << "\n";
                                califaL = false;
                                califaR = false;
                            }

                        }
                    }
                    if (abs(abs(phi1)+abs(phi2))- 3.1415926535 < 2){
                        h_CALIFAPHI->Fill(phi1,phi2);
                        h_CALIFATHETA->Fill(theta1,theta2);
                    }
                }
            } 
        }
        
	}

// cout << Eloss1.size() << "   " << Eloss2.size();
for (int i=1; i<=Eloss1.size(); i++){
    h_TOFDCC->Fill(Eloss1[i],Eloss2[i]);
}

	
TCanvas* c_LOS = new TCanvas();
c_LOS->Divide(2,1);
c_LOS->cd(1);
h_LOSBeam->Draw("colz");
c_LOS->cd(2);
h_LOSQ->Draw("hist");


TCanvas* c_TOFD = new TCanvas();
c_TOFD->Divide(2,2);
c_TOFD->cd(1);
h_TOFDQ[0]->Draw("hist");
c_TOFD->cd(2);
h_TOFDQ[1]->Draw("hist");
c_TOFD->cd(3);
h_TOFDQ[2]->Draw("hist");
c_TOFD->cd(4);
h_TOFDQ[3]->Draw("hist");

TCanvas* c_TOFDCC = new TCanvas();
c_TOFDCC->cd(1);
h_TOFDCC->Draw("colz");

TCanvas* c_CALIFAE = new TCanvas();
c_CALIFAE->cd(1);
h_CALIFAE->Draw("hist");

TCanvas* c_CALIFAECORR = new TCanvas();
c_CALIFAECORR->cd(1);
h_CALIFAECORR->Draw("colz");

TCanvas* c_CALIFATHETASUM = new TCanvas();
c_CALIFATHETASUM->cd(1);
h_CALIFATHETASUM->Draw("hist");

TCanvas* c_CALIFAA = new TCanvas();
c_CALIFAA->cd(1);
h_CALIFAA->Draw("hist");

TCanvas* c_CALIFATHETA = new TCanvas();
c_CALIFATHETA->cd(1);
h_CALIFATHETA->Draw("colz");

TCanvas* c_CALIFAPHI = new TCanvas();
c_CALIFAPHI->cd(1);
h_CALIFAPHI->Draw("colz");

}
