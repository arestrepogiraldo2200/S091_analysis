/* Original code was writen in FORTRAN by Leonid Chulkov l.chulkov@gsi.de
 *
 * The program is simulating inverse kinematics of a quasi-elastic scattering 
 * of a proton "i" (being at rest) on a cluster/nucleon "a" inside an incident
 * nucleus A. The kinematical variables of the residual fragment "B" and the
 * two scattered particles "1" (scattered) and "2" (knocked-out) are stored 
 * in the output ROOT tree.
 *
 *  A --> i  ==> B + (i -> a) =>  B + 1 + 2
 *
 * Valerii Panin October 2012 (v.panin@gsi.de)
 * Stefanos Paschalis Spring 2013, Spring 2014
 */

#include "./info/headers.hh"
#include "./info/info_p_pd.hh"
#include "libs.hh"


#define CURVE (4)
#define HEIGHT (0.5)
#define DI (1.0)      // 0.4/2

//========== Parameters for Breit-Wigner // From C.C. =========================================================================================//


#define	hbarc		197.3269718		// in  MeV fm
// factor to convert from atomic mass units to energy units in MeV/c^2
#define M_0				931.494043
//mass of neutron in u (atomic mass unit)
#define M_n				1.0086649157

TH1F *hi = new TH1F("hi","",20,-1,1);
TH1F *hnr = new TH1F("hnr","",100,-10,20);

Double_t *a;
Double_t *b;
Double_t *c;

const Double_t DEG = 180./3.141592654;
const Double_t Y_ACCEPT = 2;//deg
const Double_t X_ACCEPT = 2;//deg
const UInt_t NP = 38; // 22; // 43
Double_t slp[NP]={0};
Double_t offs[NP]={0};

Double_t funct(Double_t *x, Double_t *par){
  Double_t dxs = -1;
  if(x[0]>a[NP-1])
    dxs = (c[NP-1]+c[NP-2])/2.;
  else if(x[0]<a[0])
    dxs = c[0];
  for(Int_t i=0; i<NP; i++){
    if(x[0]>a[i] && x[0]<a[i+1]){
		 dxs = slp[i]*x[0]+offs[i];
      //dxs = (c[i]+c[i+1])/2.;    
      break;
    }
  }
  return (dxs*sin(x[0]/180.*PI));
}




TF1* f1;
TF1* f2;


Double_t bw(Double_t *x, Double_t *par){

  return TMath::BreitWigner(x[0], par[0], par[1]);
}

Double_t bw2(Double_t *x, Double_t *par) {
// peak position	(E_r)	-> par[0]
// width		(gamma)	-> par[1]
// radius		(R)	-> par[2]

	Double_t xx	     = x[0];
	float fra_m	     = Ma;
	
	Double_t mu	     = (fra_m*4*M_n)/(fra_m+4*M_n)*M_0;
	Double_t rho	     = sqrt(2*xx*mu)/hbarc*par[2];
	Double_t denominator = 1+rho*rho;
	Double_t Pl	     = (rho*rho*rho)/denominator;
	
	Double_t GAMMA       = 2*Pl*par[1]*par[1];

	Double_t DELTA       = 0;

	Double_t value       = GAMMA / ( ((par[0]+DELTA-xx)*(par[0]+DELTA-xx)) + (0.25*GAMMA*GAMMA) );

return value;
}


Double_t erf(Double_t *x, Double_t *par){

  return (TMath::Erf(par[0]*x[0])*TMath::Exp(-par[1]*x[0]));

}

Double_t eff[11]={50,78,82,90,90,90,82,80,78,70,50};
Double_t En[11]={0.25,0.75,1.25,1.75,2.25,2.75,3.25,3.75,4.25,4.75,8.25};
Double_t slp_nr[10]={0.};
Double_t offs_nr[10]={0.};



Double_t nresponse(Double_t *x, Double_t *par){

  if(x[0]<En[0]) return eff[0];
  if(x[0]>En[10]) return eff[10];
  for(Int_t i=0; i<10; i++)
    if(x[0]>En[i] && x[0]<En[i+1]) return slp_nr[i]*x[0]+offs_nr[i];


    
}
using namespace std;
Int_t calculatePDGID(int Z,int A,int I=0)
{
        Int_t pdgID=(1000000000)+(Z*10000) + (A*10) +9;
        return pdgID;
}


void run(TString fname)
{
	TF1*Zpdf = new TF1("Zpdf", "[1]*exp(-1*[0]*x)",0,1.5);
	Zpdf->SetParameter (0,SLOPE);
    	Zpdf->SetParameter(1,1);

	//=========== Getting CS parameterization ========================
	TTree *tr = new TTree("tr","data");
	//	tr->ReadFile("data_filtered_ppd_test.txt","dxs/F:erdxs/F:energy/F:angle/F");
	tr->ReadFile("data_filtered_ppd_nuclotron_700.txt","dxs/F:erdxs/F:energy/F:angle/F");
	tr->Draw("dxs:erdxs:angle","","goff");
	a = tr->GetV3();
	b = tr->GetV2();
	c = tr->GetV1();
	Double_t aerr[NP]={0};
	UInt_t Nreson = 0;

	for(Int_t i=0; i<10; i++){
	  //	  eff[i]+=10; // to bring 90->100%
	  slp_nr[i]=(eff[i+1]-eff[i])/(En[i+1]-En[i]);
	  offs_nr[i]=eff[i]-slp_nr[i]*En[i];
	}

	for(Int_t i=0; i<tr->GetSelectedRows(); i++){
		std::cout << a[i] << " " << b[i] << " " << c[i] << std::endl;
		slp[i]=(c[i+1]-c[i])/(a[i+1]-a[i]);
		offs[i]=c[i]-slp[i]*a[i];
		aerr[i]=0;
	}

	f1 = new TF1("f1",funct,0.,180.,0);
	
std::cout << "total " << f1->Integral(0,180) << std::endl;
std::cout << "in range 60,140 deg CM "<< f1->Integral(60,140) << std::endl;

  gStyle->SetOptStat(0);
  TString dir("");
  TCanvas *cresol = new TCanvas("cresol","reconstructed resolution",400,600);
  cresol->Divide(1,2,0.,0.);
  


        f2 = new TF1("f2",erf,0.,180.,2);
	//        f2->SetParameters(0.20,0.17); USED in 2013 proposal



		TF1 *fnr= new TF1("fnr",nresponse,-10,20,0);
		hnr->Eval(fnr);


	//=========== Output files =========================================
		TFile file("output.root","RECREATE");//output root file
	TTree *tree = new TTree("tree","Tree with simulated QFS kinematics");
#include "info/tree_p_pd.hh"
	gRandom = new TRandom3(); //default 
	gRandom->SetSeed(0);//using computer time
	TRandom3 r1;
	r1.SetSeed(0);


	    // Output text file for R3BROOT event generator
    ofstream outfile, outfile_ascii;
    outfile.open(fname);
    outfile_ascii.open("quasi_ascii_p_pd.txt");
    char tooutfile[300];

	//--------------------- Beam parameters -----------------------------
	double Tkin = ENERGY			* A;					 // Total kinetic energy (MeV) of the projectile
	double PA = sqrt(Tkin*(Tkin + 2*MA)); 	 // Total 3-momentum of the beam
	double EA = sqrt(MA*MA + PA*PA);      	 // Total energy of the beam
	double bA = -PA/EA;		      						 // Beta of the beam
	double gA = 1/sqrt(1-bA*bA);	      		 // Gamma of the beam
	double S_first = (EA+Mi)*(EA+Mi) - PA*PA;// Invariant mass (A+i) (Mandelstam S)

	double beta; 
	double gamma;

	//========= Starting the generator =====================================
	std::cout << "\n****** Beam parameters ********";
	std::cout << "\nMA:\t" << MA << " MeV";
	std::cout << "\nTotal momentum:\t" << PA << " MeV";
	std::cout << "\nTotal energy:\t"   << EA << " MeV";
	std::cout << "\nBeta (beam):\t" << (-bA) << "\nGamma (beam):\t" << gA << "\n\n";
	std::cout << "\nProcessing " << MAX_STORY << " events........\n\n";


	UInt_t events = 0;//generated event counter
	while(events<MAX_STORY) //eventloop
	{
	  //	  if(events%100==0)std::cout << "----- " << events << std::endl;

		//============ Getting the energy for the 8He ===================
	  //	  Tkin = 	G_Ein[events]- G_Edep[events]/1000.;		
	  Tkin = 		ENERGY	* A;					 
		//		Tkin = Tkin*0.7;
		PA = sqrt(Tkin*(Tkin + 2*MA)); 	 
		EA = sqrt(MA*MA + PA*PA);      	 
		bA = -PA/EA;		      						
		gA = 1/sqrt(1-bA*bA);	      		 
		S_first = (EA+Mi)*(EA+Mi) - PA*PA;

		//------------ Internal momentum of a cluster -------------------
		TVector3 Pa;
		Pa.SetX(r1.Gaus(0.,MOM_SIGMA));
		Pa.SetY(r1.Gaus(0.,MOM_SIGMA));
		Pa.SetZ(r1.Gaus(0.,MOM_SIGMA));

		//		std::cout << " event " << events  << std::endl;
                Double_t di = r1.Uniform(-1,1);
		hi->Fill(di);


		//------------ Internal momentum of the residual-----------------
		TVector3 PB;
		PB.SetXYZ( (-Pa.X()), (-Pa.Y()), (-Pa.Z()));
		//Tree variables for the fragmnent
		PBx=PB.X();	PBy=PB.Y(); PBz_rf = PB.Z();

		//Off-shell mass of the bound nucleon from the energy conservation
		//in the virtual dissociation A->B+a
		double rrtt = MA*MA + MB*MB - 2*MA * sqrt(MB*MB + Pa.Mag2());
		if(rrtt<=0){
			std::cout<<"\nERROR off-shell mass!!\n";//non-zero and real off-shell mass
			continue;	
		}
		double Ma_off = sqrt(rrtt);

		//Total energies of "a" and "B" in the restframe of "A"
		double Ea  = sqrt(Ma_off*Ma_off + Pa.Mag2()); 
		//		double EB  = sqrt(MB*MB + PB.Mag2()); 
		EB  = sqrt(MB*MB + PB.Mag2()); 

		//------- Lorentz transformations into laboratory system ---------
		std::pair<double, double> lora = Lorentz(gA,bA,Ea,Pa.Z());
		double EaL = lora.first; //cluster energy in lab
		Pa.SetZ(lora.second); 	 //cluster Pz in lab

		std::pair<double, double> lorB = Lorentz(gA,bA,EB,PB.Z());
		double EBL = lorB.first; //energy of the residual B in lab
		PB.SetZ(lorB.second);    //Pz of the residual B in lab

		//---------- Generating CM scattering process ----------
		double S = Ma_off*Ma_off + Mi*Mi + 2*Mi*EaL; //Mandelstam invariant
		Mandelstam_S = S;//filling tree variable
		//Now generate CM scattering kinematics
		cm_values CM = CENMASS(S,Ma_off,Mi,Ma,ISOTROPIC);
		//if(!CM.good){ std::cout << "\nERROR!!!!"; continue; }//non-physical output
		if(!CM.good) continue;//non-physical output


		TVector3 P1cm(0.,0.,1.), P2cm(0.,0.,1.);
		double phi_rand = r1.Uniform(-PI,PI);

		P2cm.SetMag(CM.p_clust);
		P2cm.SetTheta(CM.theta_clust);
		P2cm.SetPhi(phi_rand);

		P1cm.SetX(-P2cm.X());
		P1cm.SetY(-P2cm.Y());
		P1cm.SetZ(-P2cm.Z());

		//------- Calculate realtive to the direction of the quasi-particle (cluster) --------
		double beta_cm = -Pa.Mag()/(EaL+Mi);
		double gamma_cm = 1/sqrt(1-beta_cm*beta_cm);

		std::pair<double, double> lora1 = Lorentz(gamma_cm,beta_cm,CM.e_scat,P1cm.Z());	
		std::pair<double, double> lora2 = Lorentz(gamma_cm,beta_cm,CM.e_clust,P2cm.Z());

		P1cm.SetZ(lora1.second);
		P2cm.SetZ(lora2.second);

		//-------- Rotating back to the beam direction -----------
		TVector3 P1L = DREHUNG(P1cm,Pa);
		TVector3 P2L = DREHUNG(P2cm,Pa);

		//--------- Filling in the ROOTTree variables------------
		theta_1 = P1L.Theta();		
		theta_2 = P2L.Theta();		
		theta_B = PB.Theta();		

		phi_1 = P1L.Phi();		
		phi_2 = P2L.Phi();		
		phi_B = PB.Phi();		

		P1x = P1L.X();
		P1y = P1L.Y();
		P1z = P1L.Z();

		P2x = P2L.X();
		P2y = P2L.Y();
		P2z = P2L.Z();

		PBz_lab = PB.Z();

		E1 = sqrt(Mi*Mi + P1L.Mag2()) - Mi;
		E2 = sqrt(Ma*Ma + P2L.Mag2()) - Ma;
		EB = sqrt(MB*MB + PB.Mag2())  - MB;

		th1_cm  = CM.theta_scat;
		th2_cm  = CM.theta_clust; 
		P1_cm 	= CM.p_scat;
		P2_cm		= CM.p_clust;
		Moff 		= Ma_off;
		Mandelstam_T = CM.T;
		Opang=acos(sin(P1L.Theta())*sin(P2L.Theta())*cos(P1L.Phi()-P2L.Phi())+cos(P1L.Theta())*cos(P2L.Theta()));

		double df = fabs(phi_1-phi_2);

		if(df > 0 && df <= PI) Dif_phi = df;
		else  Dif_phi = 2*PI - df;


		double Vx = r1.Gaus(MEANX,SIGMAX);
	        double Vy = r1.Gaus(MEANY,SIGMAY);
        	double Vz = Zpdf->GetRandom()-0.75;
        // the new R3BAsciiGenerator wants this as an input:
        // eventId >> nTracks >> pBeam;
        // iPid  >> iZ >> iA >> px >> py >> pz >> vx >> vy >> vz;
 
        sprintf(tooutfile,
                "%d\t2\t%0.5E\n1000010020\t1\t1\t%0.5E\t%0.5E\t%0.5E\t%0.5E\t%0.5E\t%0.5E\n2212\t1\t1\t%0.5E\t%0.5E\t%0.5E\t%0.5E\t%0.5E\t%0.5E\n",
                events,
                PA / 1000,
                P2x / 1000,
                P2y / 1000,
                P2z / 1000,
                Vx,
                Vy,
                Vz,
                P1x / 1000,
                P1y / 1000,
                P1z / 1000,
                Vx,
                Vy,
                Vz);

    outfile_ascii << tooutfile; // create an input for the R3BAsciiGenerator

        Double_t P3F = sqrt(PA * PA + P1L.Mag2() - 2 * PA * P1L.Z());
        Double_t A = MA * MA - 2 * EA * sqrt(Mi * Mi + P1L.Mag2()) + 2 * PA * P1L.Z();
        Double_t B = A + 2 * Mi * Mi;
        Double_t QUATER = B + sqrt(B * B + 4 * Mi * Mi * P3F * P3F - A * A);
        Double_t ARAMISS = sqrt(QUATER) - MA;

        sprintf(tooutfile,
                "\t%0.5E\t%0.5E\t%0.5E\t%0.5E\t%0.5E\t%0.5E\t%0.5E\t%0.5E\t%0.5E\t%0.5E\t%0.5E\t%0.5E\t%0.5E\t%0.5E\t%"
                "0.5E\t%0.5E\t%0.5E\t%0.5E\t%0.5E\t%0.5E\t%0.5E\n",
                P2x,
                P2y,
                P2z,
                P1x,
                P1y,
                P1z,
                PBx,
                PBy,
                PBz_lab,
                MA - Ma - MB,
                E1,
                theta_1,
                phi_1,
                E2,
                theta_2,
                phi_2,
                EB,
                theta_B,
                phi_B,
                ARAMISS,
                Mandelstam_T);

        outfile << tooutfile;
		//if((theta_1*DEG)>10. || (theta_2*DEG)>10.) continue;
		//if((theta_1*DEG)>7. || (theta_2*DEG)>7.) continue;

		//Calculating x and y angles
		double p4he = sqrt(P2x*P2x + P2y*P2y + P2z*P2z);
		xang_4He = asin(P2x/p4he);
		yang_4He = asin(P2y/p4he);

		double pprot = sqrt(P1x*P1x + P1y*P1y + P1z*P1z);
		xang_p = asin(P1x/pprot);
		yang_p = asin(P1y/pprot);

// 		if(abs(xang_4He*DEG)>7.000 || abs(xang_p*DEG)>7.000 ||
// 		   abs(yang_4He*DEG)>2.5 || abs(yang_p*DEG)>2.5) continue;

		//============= 8He =======================
		Brho_8He = 0;
		beta = 0;
		gamma = 0;
		beta = -bA;
		gamma = gA;
		Brho_8He = UM * LIGHT/E * MA/UNIT/2. * beta * gamma;

		//============= 4He =======================
		Brho_4He = 0;
		beta = 0;
		gamma = 0;
		beta = p4he/(E2+Ma);
		gamma = 1/sqrt(1-beta*beta); 
		Brho_4He = UM * LIGHT/E * 4.002603/2. * beta * gamma;


		////============= proton ==============
		Brho_p = 0;
		beta = 0;
		gamma = 0;
		beta = pprot/(E1+Mi);
		gamma = 1/sqrt(1-beta*beta); 
		Brho_p = UM * LIGHT/E * 1.00727646677 * beta * gamma;

		if(/*events>10 && */(events%(MAX_STORY/200)==0)){
		  //		  Z_targ = Z_targ; std::cout << "\nTarget Z = " << Z_targ << " um\n";
		  std::cout<< events <<" of "<<MAX_STORY<<" ("<<(float)events/MAX_STORY*100<<"%)"<<std::endl;
		}
 		else if((events%1)==0){;}
  		else{events++; continue;}

  		if(0/*fabs(xang_4He*DEG)>7.000 || fabs(xang_p*DEG)>7.000 ||
  		   fabs(yang_4He*DEG)>2.5 || fabs(yang_p*DEG)>2.5 || 
        		  Brho_4He < 1.500 || Brho_p < 1.500*/){;}
		/*  		if(fabs(xang_4He*DEG)>7.000 || fabs(xang_p*DEG)>7.000 ||
  		   fabs(yang_4He*DEG)>2.5 || fabs(yang_p*DEG)>2.5 || 
		   Brho_4He < 1.500 || Brho_p < 1.500){;} */
 		else{
		  tree->Fill();
		  //		events++;
		}
		events++;
	}
	std::cout << Nreson << std::endl;
	std::cout << tree->GetEntries() << std::endl;

	//tree->Print();
	tree->AutoSave();
	hi->Write();
	hnr->Write();
	fnr->Write();
	cresol->Write();
	file.Close();
	outfile.close();
    	outfile_ascii.close();
	std::cout << "\nDone!\t @(O.O)@ \n\n";

	return;
}

//---- Two consecutive rotations 
//first around Z on <phi>, then around new X' on <theta> (1=Pcm, 2=Pa in lab)
TVector3 DREHUNG(TVector3 v1,TVector3 v2) 
{
	double CT = v2.Z()/v2.Mag(); // cos(theta) of v2 wrt. Z-axis
	double ST = sqrt(1-CT*CT);   // sin(theta)
	double CF = v2.X()/v2.Mag()/ST;
	double SF = v2.Y()/v2.Mag()/ST;

	TVector3 v3;
	double _v3x =  v1.X()*CT*CF - v1.Y()*SF + v1.Z()*ST*CF;
	double _v3y =  v1.X()*CT*SF + v1.Y()*CF + v1.Z()*ST*SF;
	double _v3z = -v1.X()*ST   +  v1.Z()*CT;
	v3.SetXYZ(_v3x,_v3y,_v3z);
	return v3;
}

//Kinematical function
double CINEMA(double x,double y,double z)
{	
	double lambda = x*x + y*y + z*z - 2*x*y - 2*x*z - 2*y*z;
	return lambda;
}
;   // Internal momentum spread (Gauss)
// Calculate elastic scattering kinematics in CM-system (1-target proton, 2-cluster)
cm_values CENMASS(double s,double m2off,double m1,double m2,bool isotropic)
{
	cm_values output;
	output.good=false;
	double X = s;
	double Y = m2off*m2off;
	double Z = m1*m1;
	double sqrs = sqrt(s);

	// Kinematics before the scattering process
	// (with one off-shell mass)
	double p2_off = sqrt(CINEMA(X,Y,Z))/2/sqrs;
	double p1_off = p2_off;
	// CM energies
	double e1_off = (s+Z-Y)/2/sqrs;
	double e2_off = (s+Y-Z)/2/sqrs;

	// Now take the real masses (after scattering)
	Y = m2*m2;  Z = m1*m1;
	//And check whether the kinematical function is ok
	//for this specific kinematical case
	double ERROR_CI = CINEMA(X,Y,Z);
	if(ERROR_CI <= 0.){
		//std::cout << "\nERROR!!! Kinematical function is negative!";
		return output;
	}

	// Kinematics after the scattering process
	// (with all real masses)
	double p2 = sqrt(CINEMA(X,Y,Z))/2/sqrs;
	double p1 = p2;
	double e1 = (s+Z-Y)/2/sqrs;
	double e2 = (s+Y-Z)/2/sqrs;

	// Let's consider momentum transfer <t> from the
	// target particle 1 to the cluster 2
	double tmax = 2*(m1*m1 - e1_off*e1 - p1_off*p1);//COSINE=(-1)
	double tmin = 2*(m1*m1 - e1_off*e1 + p1_off*p1);//COSINE=(1)
	//std::cout << "\n\n Tmax = " << tmax;
	//std::cout << "\n Tmin = " << tmin;
	//std::cout << "\n Mandels = " << X;
	double cmth;
	double t;
	// Generate random momentum transfer for this kinematical case
	//if(!isotropic){ t = get_T(s,tmax); }			//Using parameterized cross sections
	if(!isotropic){

	  //	  cmth = f1->GetRandom(160.,180.);
	  cmth = f1->GetRandom(30,180.);
		t= m2off*m2off + m2*m2 - 2*e2_off*e2 + 2*p2_off*p2*cos(cmth*PI/180.);
		//		std::cout << t << std::endl;
		//		double t_max = -2*p1_off*p1_off*(1-cos(PI));
		//		Double_t rr = gRandom->Uniform(-1.,1.);// to randomize wrt 90 degrees
		//		if(rr>0) t = t_max - t;
	}			//Using parameterized cross sections
	else{ t = gRandom->Uniform(4.55994e+06, 5.81787e+07) * (-1); } //Isotropic scattering

	double COSINE = (t - m2off*m2off - m2*m2 + 2*e2_off*e2)/(2*p2_off*p2);
	//double COSINE = (t - 2*m1*m1 + 2*e1_off*e1)/(2*p1_off*p1);
	if(fabs(COSINE)>1){//momentum transfer out of range
	//	std::cout << "\nERROR! Scattering cosine is larger than 1";
		return output;
	}

	//CM scattering angles
	//double theta1 = acos(COSINE);
	double theta2 = cmth*PI/180.;
	double theta1 = PI - theta2;

	output.e_clust = e2;
	output.p_clust = p2;
	output.theta_clust = theta2;

	output.e_scat = e1;
	output.p_scat = p1;
	output.theta_scat = theta1;

	output.T = t;
	output.good = true;

	return output;
}

//outfile_ascii.close();


// Calculate 3-momentum in CM system of two particles M1 and M2
// when M1 has kinetic energy TLAB and M2 is at rest
double momentum_CM(double TLAB,double M1,double M2)
{
	//Particle M2 is assumed to be in rest
	double PLAB = sqrt(TLAB*(TLAB + 2*M1));//  Total 3-momentum of an incident particle in Lab
	double ELAB = sqrt(PLAB*PLAB + M1*M1); //  Total energy of an incident particle in lab
	double SLAB = M1*M1 + M2*M2 + 2*M2*ELAB;// Mandelstam invariant S in lab
	double PCM = PLAB * M2 / sqrt(SLAB); // Momentum of both particles in CM frame
	return PCM;
}

std::pair<double, double> Lorentz(double g,double b,double e,double p)
{
	double eL = g*e - g*b*p;
	double pL = g*p - g*b*e;
	return std::make_pair(eL, pL);
}

// Returns a random value of mandelstam T (in (MeV/c)² units)
// distributed according to the parameterized proton-proton
// invarant cross section. Pass as a parameter "sm" the 
// Mandelstam variable S (in MeV²)
// and the maximum possible momentum transfer  
double get_T(double sm, double max)
{
	//TRandom1 rand;
	//rand.SetSeed(0);

	double Tmax = max*0.000001;//convert to GeV² units
	//double Tmin = min*0.000001;

	//double Tmax = -2*pCM*pCM*(1 - cos(PI))*0.000001; //in (GeV/c)²
	Double_t rr = gRandom->Uniform(-1.,1.);// to randomize wrt 90 degrees
	double mandels = sm * 0.000001; // in GeV²
	//std::cout << "\nMandelstam S = " << mandels << "\t Tmax/2 = " << Tmax/2 << "\t Random: " << rr;

	//Probability function from the parameterization
	TF1 * foo = new TF1("foo","[0]*exp(x*[1])*(1+0.02*exp((-6)*x))",Tmax/2,0);
	double c = 0.; 
	if(mandels<=4.79) c = -3283.75 + 3064.11*mandels - 1068.44 *mandels*mandels + 164.844*pow(mandels,3) - 9.48152*pow(mandels,4);
	else if(mandels>4.79) c = -776.822 + 586.016*mandels - 175.347 *mandels*mandels + 26.1823*pow(mandels,3) - 1.94889*pow(mandels,4) + 0.0578352*pow(mandels,5);

	foo->FixParameter(0, 25.); //normalization constant (could be anything)
	foo->FixParameter(1, c);	

	double Trand = foo->GetRandom(Tmax/2,0.); //from 90 to 0 degrees
	if(rr>0) Trand = Tmax - Trand; // symmetrization relative to 90 degrees
	//std::cout << "\n Tmax/2 = " << Tmax/2 *  1000000;
	//std::cout << "\n Random T = " << Trand*1000000; 
	delete foo;
	return (Trand*1000000); // returning value in MeV²
}

int main()
{
	run("quasi2.out");
	return 0;
}

