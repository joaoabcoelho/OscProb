#include "Utils.h"

//.............................................................................
bool TestAvgProb(OscProb::PMNS_Base* p, double energy, double &max_diff){

  double dE = 0.1 * energy;
  double prec = 1e-4;
  p->SetAvgProbPrec(prec);

  for(int flvi=0; flvi<3; flvi++){
  for(int flvf=0; flvf<3; flvf++){

    double avg_prob = p->AvgProb(flvi, flvf, energy, dE);

    int npts = 1000;
    double avg_test = 0;
    for(int i=0; i<npts; i++){
      double energy_i = energy + dE*((i+0.5)/npts - 0.5);
      avg_test += p->Prob(flvi, flvf, energy_i) / npts;
    }

    if(abs(avg_prob - avg_test) > max_diff){
      max_diff = abs(avg_prob - avg_test);
    }

    if(abs(avg_prob - avg_test) > 5*prec){
      cerr << "Found mismatch in AvgProb("
           << flvi << ", " << flvf << ", "
           << energy << ", " << dE << ") "
           << " with IsNuBar = " << p->GetIsNuBar() << endl
           << "Difference is "
           << "abs(" << avg_prob << " - " << avg_test << ")"
           << " = " << abs(avg_prob - avg_test)
           << " > " << 5*prec << " threshold"
           << endl;
      return false;
    }

  }}

  return true;

}

//.............................................................................
bool TestParallel(OscProb::PMNS_Base* p, double energy){

  double dE = 0.1 * energy;
  double prec = 1e-4;
  p->SetAvgProbPrec(prec);

  OscProb::matrixD pmatrix = p->ProbMatrix(3,3, energy);
  OscProb::matrixD amatrix = p->AvgProbMatrix(3,3, energy, dE);

  for(int flvi=0; flvi<3; flvi++){

    OscProb::vectorD pvector = p->ProbVector(flvi, energy);
    OscProb::vectorD avector = p->AvgProbVector(flvi, energy, dE);

    for(int flvf=0; flvf<3; flvf++){

      double avg  = p->AvgProb(flvi, flvf, energy, dE);
      double prob = p->Prob(flvi, flvf, energy);

      if(abs(prob - pmatrix[flvi][flvf]) > 1e-12){
        cerr << "Found mismatch in ProbMatrix("
             << flvi << ", " << flvf << ") "
             << " with IsNuBar = " << p->GetIsNuBar()
             << " and E = " << p->GetEnergy() << endl
             << "Difference is "
             << "abs(" << prob << " - " << pmatrix[flvi][flvf] << ")"
             << " = " << abs(prob - pmatrix[flvi][flvf])
             << endl;
        return false;
      }

      if(abs(prob - pvector[flvf]) > 1e-12){
        cerr << "Found mismatch in ProbVector("
             << flvi << ", " << flvf << "): "
             << " with IsNuBar = " << p->GetIsNuBar()
             << " and E = " << p->GetEnergy() << endl
             << "Difference is "
             << "abs(" << prob << " - " << pvector[flvf] << ")"
             << " = " << abs(prob - pvector[flvf])
             << endl;
        return false;
      }

      if(abs(avg - amatrix[flvi][flvf]) > 1e-12){
        cerr << "Found mismatch in AvgProbMatrix("
             << flvi << ", " << flvf << ", " << energy << ", " << dE << ") "
             << " with IsNuBar = " << p->GetIsNuBar() << endl
             << "Difference is "
             << "abs(" << avg << " - " << amatrix[flvi][flvf] << ")"
             << " = " << abs(avg - amatrix[flvi][flvf])
             << endl;
        return false;
      }

      if(abs(avg - avector[flvf]) > 1e-12){
        cerr << "Found mismatch in AvgProbVector("
             << flvi << ", " << flvf << ", " << energy << ", " << dE << "): "
             << " with IsNuBar = " << p->GetIsNuBar() << endl
             << "Difference is "
             << "abs(" << avg << " - " << avector[flvf] << ")"
             << " = " << abs(avg - avector[flvf])
             << endl;
        return false;
      }

    }

  }

  return true;

}

//.............................................................................
bool TestNominal(string model, double &max_diff){

  max_diff = 0;

  double prec = 1e-12;

  if(model == "Fast") return true;

  OscProb::PMNS_Base* p0 = GetModel("Fast");
  OscProb::PMNS_Base* p = GetModel(model, true);

  if(model == "Iter"){
    prec = 1e-3;
    static_cast<OscProb::PMNS_Iter*> (p)->SetPrec(0.5*prec);
  }

  SetTestPath(p0);
  SetTestPath(p);

  int nbins = 100;
  vector<double> xbins = GetLogAxis(nbins, 0.1, 100);
  for(int isnb=0; isnb<2; isnb++){

    p->SetIsNuBar(isnb);
    p0->SetIsNuBar(isnb);

    for(int i=0; i<=nbins; i++){

      double energy = xbins[i];

      for(int flvi=0; flvi<3; flvi++){
      for(int flvf=0; flvf<3; flvf++){

        double nom_prob = p0->Prob(flvi, flvf, energy);
        double alt_prob = p->Prob(flvi, flvf, energy);

        if(abs(nom_prob - alt_prob) > max_diff){
          max_diff = abs(nom_prob - alt_prob);
        }

        if(abs(nom_prob - alt_prob) > prec){

          cerr << "Found mismatch in nominal Prob("
               << flvi << ", " << flvf << ", " << energy << ") "
               << " with IsNuBar = " << p->GetIsNuBar() << endl
               << "Difference is "
               << "abs(" << nom_prob << " - " << alt_prob << ")"
               << " = " << abs(nom_prob - alt_prob)
               << " > " << prec << " threshold"
               << endl;

          cerr << Color::FAILED << " Model PMNS_" << model
               << " comparison to nominal" << endl;

          delete p;

          return false;

        }

      }}

    }

  }

  if(p)  delete p;
  if(p0) delete p0;

  return true;

}
//.............................................................................
bool TestCache(string model){

  double prec = 1e-12;

  OscProb::PMNS_Base* p = GetModel(model);

  // Set a path with Ne = 1 or 2
  p->SetPath(1000,1);
  p->AddPath(1000,2);

  p->SetUseCache(true);

  // This will cache Ne*E = 1 or 2;
  p->Prob(1,1,1);

  // This will use the Ne*E = 2 cache for Ne = 1
  double prob1 = p->Prob(1,1,2);

  // Now compute the same without caching
  p->SetUseCache(false);
  double prob0 = p->Prob(1,1,2);

  delete p;

  if(abs(prob0 - prob1) > prec){

    cerr << "Found mismatch in caching Prob(1,1,2)" << endl
         << "Difference is "
         << "abs(" << prob0 << " - " << prob1 << ")"
         << " = " << abs(prob0 - prob1)
         << endl;

    cerr << Color::FAILED << " Model PMNS_" << model
         << " caching system" << endl;

    return false;

  }

  return true;

}

//.............................................................................
///
/// CPT requires P(nubar_a -> nubar_b; V) = P(nu_b -> nu_a; -V) in constant
/// density for any mixing matrix, unitary or not. Use complex alpha
/// parameters, in vacuum and in matter. The sign of both potentials is
/// flipped for neutrinos with Z/A = -1/2 and a factor -1/3 on the neutron
/// one: rho*Z/A = 2 -> -2 and rho*(1 - Z/A)/2 = 1 -> 3 * (-1/3).
///
bool TestCPTNUNM(){

  double prec = 1e-12;

  OscProb::PMNS_NUNM* nunm = GetNUNM(true);
  nunm->SetAlpha(1,0, 0.02,  0.4);
  nunm->SetAlpha(2,0, 0.04, -2.0);
  nunm->SetAlpha(1,1, -0.02, 0);
  nunm->SetAlpha(2,1, 0.05,  1.2);
  nunm->SetAlpha(2,2, -0.03, 0);

  OscProb::PMNS_Base* p = nunm;

  double max_diff = 0;
  int nbins = 100;
  vector<double> xbins = GetLogAxis(nbins, 0.1, 100);
  for(double rho : {0., 4.}){
  for(int i=0; i<=nbins; i++){

    p->SetIsNuBar(false);
    p->SetPath(3000, rho, -0.5);
    nunm->SetFracVnc(-1./3);
    OscProb::matrixD nu = p->ProbMatrix(3,3, xbins[i]);
    p->SetIsNuBar(true);
    p->SetPath(3000, rho, 0.5);
    nunm->SetFracVnc(1);
    OscProb::matrixD nb = p->ProbMatrix(3,3, xbins[i]);

    for(int flvi=0; flvi<3; flvi++){
    for(int flvf=0; flvf<3; flvf++){
      max_diff = max(max_diff, abs(nb[flvi][flvf] - nu[flvf][flvi]));
      max_diff = max(max_diff, abs(nb[flvi][flvf] - p->Prob(flvi, flvf, xbins[i])));
    }}

  }}

  delete p;

  if(max_diff > prec){
    cerr << Color::FAILED << " Model PMNS_NUNM CPT, max difference "
         << max_diff << " > " << prec << endl;
    return false;
  }

  cout << Color::PASSED << " PMNS_NUNM CPT with max error: "
       << max_diff << endl;

  return true;

}

//.............................................................................
bool TestMethodsModel(OscProb::PMNS_Base* p, string model){

  double nom_max_diff;
  if(!TestNominal(model, nom_max_diff)) return false;
  if(!TestCache(model)) return false;

  SetTestPath(p);

  int nbins = 30;
  vector<double> xbins = GetLogAxis(nbins, 0.1, 100);
  double avg_max_diff = 0;
  for(int isnb=0; isnb<2; isnb++){

    p->SetIsNuBar(isnb);

    for(int i=0; i<=nbins; i++){

      double energy = xbins[i];

      if(!TestParallel(p, energy)){
        cerr << Color::FAILED << " Model PMNS_" << model
             << " parallel methods" << endl;
        return false;
      }

      if(!TestAvgProb(p, energy, avg_max_diff)){
        cerr << Color::FAILED << " Model PMNS_" << model
             << " AvgProb" << endl;
        return false;
      }

    }

  }

  cout << Color::PASSED << " PMNS_" << model
       << " with max nominal error: "
       << nom_max_diff
       << " and max AvgProb error: "
       << avg_max_diff << endl;

  return true;

}

//.............................................................................
int TestMethods(vector<string> models = {}){

  if(!models.size()) models = GetListOfModels();

  bool pass_all = true;

  cout << endl << string(28,'=') << " Test All Prob Methods " << string(29,'=') << endl;

  for(int i=0; i<models.size(); i++){

    OscProb::PMNS_Base* p = GetModel(models[i]);
    pass_all *= TestMethodsModel(p, models[i]);
    if(models[i] == "NUNM") pass_all *= TestCPTNUNM();

    delete p;

  }
  cout << string(80,'=') << endl;

  cout << endl << string(28,'=') << " Test Benchmark Values " << string(29,'=') << endl;

  for(int i=0; i<models.size(); i++){

    OscProb::PMNS_Base* p = GetModel(models[i]);
    pass_all *= !CheckProb(p, "PMNS_"+models[i]+"_test_values.root");

    delete p;

  }
  cout << string(80,'=') << endl;

  return !pass_all;

}
