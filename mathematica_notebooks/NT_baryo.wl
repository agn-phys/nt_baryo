(* ::Package:: *)

(* ::Text:: *)
(*1) Contiene rate semplificate + Lagrangiana generale*)
(**)
(*2) Contiene  le rate dello scenario SUSY dei paper*)
(**)
(*Basato su paper pubblicati, dovrebbe funzionare bene - bino/gluino*)


(* ::Title:: *)
(*Functions*)


(* ::Subsubsection:: *)
(*Number of relativistic degrees of freedom*)


(* ::Text:: *)
(*The number of relativistic degrees of freedom can be approximated by the following functions. *)
(*gR represents the effective number of degrees of freedom contributing to the energy density*)
(*gS represents the effective number of degrees of freedom contributing to the entropy density*)
(**)
(*(See Introduction to Cosmology, Rood)*)


(* ::Input:: *)
(*a0R=1.21;*)
(*a1R={0.572,0.330,0.579,0.138,0.108};*)
(*a2R={-8.77,-2.95,-1.80,-0.162,3.76};*)
(*a3R={0.682,1.01,0.165,0.934,0.869};*)


(* ::Input:: *)
(*a0S=1.36;*)
(*a1S={0.498,0.327,0.579,0.140,0.109};*)
(*a2S={-8.74,-2.89,-1.79,-0.102,3.82};*)
(*a3S={0.693,1.01,0.155,0.963,0.907};*)


(* ::Input:: *)
(*gR[t_]=Exp[a0R+Sum[a1R[[i]]*(1+Tanh[(t-a2R[[i]])/(a3R[[i]])]),{i,1,5}]]; (*t=Log[T/1 GeV] *)*)
(*gS[t_]=Exp[a0S+Sum[a1S[[i]]*(1+Tanh[(t-a2S[[i]])/(a3S[[i]])]),{i,1,5}]];*)
(*(*t=Log[T/1 GeV] *)*)


(* ::Input:: *)
(*Show[LogLogPlot[gR[-t],{t,0.5,20},PlotStyle->Blue],*)
(*Plot[69/4,{t,0,100},ScalingFunctions->{"Log","Log"},PlotStyle->Dashed] (*QCD phase transition*),*)
(*LogLogPlot[gS[-t],{t,0.5,20},PlotStyle->Red]]*)


(* ::Text:: *)
(*See for instance Matts Roos, Introduction to cosmology*)


(* ::Input:: *)
(*D[gR[Log[T]],T]//Simplify*)


(* ::Input:: *)
(*(*dgeff/dT*)*)
(*dgR[T_]=1/T 2.343834121327354` E^(0.108` Tanh[1.1507479861910241` (-3.76`+Log[T])]+0.138` Tanh[1.070663811563169` (0.162` +Log[T])]+0.579` Tanh[6.0606060606060606` (1.8` +Log[T])]+0.33` Tanh[0.9900990099009901` (2.95` +Log[T])]+0.572` Tanh[1.4662756598240467` (8.77` +Log[T])]) (1.` Sech[1.1507479861910241` (-3.76`+Log[T])]^2+1.1888532000951701` Sech[1.070663811563169` (0.162` +Log[T])]^2+28.235185185185184` Sech[6.0606060606060606` (1.8` +Log[T])]^2+2.6289878987898794` Sech[0.9900990099009901` (2.95` +Log[T])]^2+6.748506571087215` Sech[1.4662756598240467` (8.77` +Log[T])]^2);*)


(* ::Input:: *)
(*D[gS[Log@T],T]//Simplify*)


(* ::Input:: *)
(*(*dheff/dT*)*)
(*hS[T_]=(E^(1.36` +0.109` (1+Tanh[1.1025358324145533` (-3.82`+Log[T])])+0.14` (1+Tanh[1.0384215991692627` (0.102` +Log[T])])+0.579` (1+Tanh[6.451612903225807` (1.79` +Log[T])])+0.327` (1+Tanh[0.9900990099009901` (2.89` +Log[T])])+0.498` (1+Tanh[1.443001443001443` (8.74` +Log[T])])) ((0.12017640573318632` Sech[1.1025358324145533` (-3.82`+Log[T])]^2)/T+(0.14537902388369678` Sech[1.0384215991692627` (0.102` +Log[T])]^2)/T+(3.735483870967742` Sech[6.451612903225807` (1.79` +Log[T])]^2)/T+(0.3237623762376238` Sech[0.9900990099009901` (2.89` +Log[T])]^2)/T+(0.7186147186147186` Sech[1.443001443001443` (8.74` +Log[T])]^2)/T));*)


(* ::Input:: *)
(*D[gS[Log@T],T]/hS[T]//Simplify*)


(* ::Input:: *)
(*s[t_]:=((2 \[Pi]^2)/45) gS[t]Exp[t](*entropy density ??*)*)


(* ::Title:: *)
(*Simplified models*)


(* ::Chapter::Closed:: *)
(*Cosmological Baryogenesis at low temperatures*)


(* ::Text:: *)
(*Notes from Nuclear Physics B, 241(1), 309-332*)


(* ::Text:: *)
(*B-violating interactions can produce a net baryon number at temperatures of order 1 TeV. This requirement is met by the introduction of two massive Majorana fermions Nr which have no gauge interactions and with Majorana masses Mr, where M2 = 1 TeV such that M1<M2.*)
(*Introduce also a scalar field \[CapitalPhi] that transforms as an SU(3) triplet, SU(2) singlet with hypercharge -1/3 and M\[CapitalPhi]^2 = (10^2-10^3 TeV)^2.*)
(**)
(*Take the coupling constants to be of order \[Lambda].*)


(* ::Section:: *)
(*Thermal averages*)


(* ::Subsection::Closed:: *)
(*Annihilation processes (\[CapitalDelta]B=0)*)


(* ::Subsubsection:: *)
(*Pair annihilation of 2 Nr into quarks: NrNr -> qqbar*)


(* ::Input:: *)
(*IBB[x_]:=Piecewise[{{6 ((BesselK[3,x]/BesselK[2,x])^2-(BesselK[1,x]/BesselK[2,x])^2),x<=350},{6 (8/x+4/x^2),x>350}}];*)


(* ::Input:: *)
(*\[Sigma]vSM[mr_,m0_,\[Lambda]_,x_]:=(9 \[Lambda]^4 mr^2 IBB[x])/((256\[Pi])(*(128 \[Pi])*) m0^4);*)


(* ::Input:: *)
(*9*6/128//N*)
(*9*6/(256)//N(*2 = symmetry factor*)*)


(* ::Input:: *)
(*27/128//N*)


(* ::Subsubsection:: *)
(*N1N2 -> qqbar ??*)


(* ::Input:: *)
(*It[x_?NumericQ,\[Xi]_?NumericQ]:=NIntegrate[1/(z^2+x^2) Sqrt[z^2-(\[Xi] x-x)^2] Sqrt[z^2-(\[Xi] x+x)^2] (z^2-(\[Xi] x)^2+x^2) (z^2+(\[Xi] x)^2-x^2) (2 z^2+x^2) BesselK[1,z],{z,x (1+\[Xi]),\[Infinity]}]/(x^6 \[Xi]^2 BesselK[2,x] BesselK[2,\[Xi] x])*)


(* ::Input:: *)
(*(*F12[x_,\[Xi]_]=Piecewise[{{It[x,\[Xi]],x (1+\[Xi])\[LessEqual]400},{It[400/(1+\[Xi]),\[Xi]],x (1+\[Xi])>400}}];*)*)


(* ::Input:: *)
(*(*\[Sigma]v12[mB_,m0_,\[Lambda]_,\[Xi]_,x_]=(9 \[Lambda]^4 mB^2 F12[x,\[Xi]])/((256 \[Pi]) m0^4);*)*)


(* ::Input:: *)
(*F12[x_]:=Piecewise[{{(2 BesselK[4,x])/BesselK[2,x]+1,x<=400},{3+12/x+30/x^2,x>400}}];*)


(* ::Input:: *)
(*\[Sigma]v12[mB_,m0_,\[Lambda]_,x_]:=(9 \[Lambda]^4 mB^2 F12[x])/((64 \[Pi]) m0^4);*)


(* ::Subsubsection:: *)
(*N2q -> N1q + and N1q -> N2q*)


(* ::Input:: *)
(*Series[(8*BesselK[4,1/y]/BesselK[2,1/y]+1),{y,0,2}]*)


(* ::Input:: *)
(*Fq[x_]=Piecewise[{{4 ((8 BesselK[4,x])/BesselK[2,x]+1),x<=400},{4 (9+48/x+120/x^2),x>400}}];*)


(* ::Input:: *)
(*\[Sigma]vq[mB_,m0_,\[Lambda]_,x_]=(\[Lambda]^4 mB^2 Fq[x])/((512 \[Pi]) m0^4);*)


(* ::Subsection::Closed:: *)
(*Annihilation processes (\[CapitalDelta]B!=0)*)


(* ::Subsubsection:: *)
(*Nrqbar -> qq and Nrq -> qbarqbar*)


(* ::Input:: *)
(*Series[(5*BesselK[4,1/y]/BesselK[2,1/y]+1),{y,0,2}]*)


(* ::Input:: *)
(*Frq[x_]=Piecewise[{{4 ((5 BesselK[4,x])/BesselK[2,x]+1),x<=400},{4 (6+30/x+75/x^2),x>400}}];*)


(* ::Input:: *)
(*(*\[Sigma]vrq[mB_,m0_,\[Lambda]_,x_]=(117 \[Lambda]^4 mB^2 Frq[x])/((2304 \[Pi]) m0^4);*)*)
(*\[Sigma]vrq[mr_,m0_,\[Lambda]_,x_]=(117 \[Lambda]^4 mr^2 Frq[x])/((2304 \[Pi]) m0^4);*)


(* ::Input:: *)
(*13/64//N*)


(* ::Input:: *)
(*4*117/2304//N*)


(* ::Subsection::Closed:: *)
(*Decays*)


(* ::Subsubsection:: *)
(*Nr -> qqq & Nr -> qbarqbarqbar (\[CapitalDelta]B != 0)*)


(* ::Input:: *)
(*\[CapitalGamma]r[mr_,m0_,\[Lambda]_,x_]=Piecewise[{{(117 \[Lambda]^4 mr^5 BesselK[1,x])/((1024 \[Pi]^3) m0^4 BesselK[2,x]),x<=100},{(117 \[Lambda]^4 mr^5)/((1024 \[Pi]^3) m0^4),x>100}}];*)


(* ::Input:: *)
(**)


(* ::Subsubsection:: *)
(*N2->N1qqbar (\[CapitalDelta]B=0)*)


(* ::Input:: *)
(*\[CapitalGamma]12[mB_,m0_,\[Lambda]_,x_]=Piecewise[{{(9 \[Lambda]^4 mB^5 BesselK[1,x])/((1024 \[Pi]^3) m0^4 BesselK[2,x]),x<=100},{(9 \[Lambda]^4 mB^5)/((1024 \[Pi]^3) m0^4),x>100}}];*)


(* ::Subsection::Closed:: *)
(*Asymmetries in \[CapitalDelta]B!=0 processes*)


(* ::Subsubsection:: *)
(*\[CapitalDelta]\[CapitalGamma] = \[CapitalGamma](N2 -> qqq) - \[CapitalGamma](N2 -> qbar qbar qbar)*)


(* ::Input:: *)
(*\[CapitalDelta]\[CapitalGamma][mB_,m0_,\[Lambda]_,x_]=Piecewise[{{(9 \[Lambda]^6 mB^7 BesselK[1,x])/((40960 \[Pi]^4) m0^6 BesselK[2,x]),x<=100},{(9 \[Lambda]^6 mB^7)/((40960 \[Pi]^4) m0^6),x>100}}];*)


(* ::Subsubsection:: *)
(*\[CapitalDelta]\[Sigma]2v = \[Sigma]v(N2qbar->qq) - \[Sigma]v(N2q -> qbar qbar)*)


(* ::Input:: *)
(*I\[Sigma][x_?NumericQ]:=NIntegrate[(z^2-x^2)^2 z^4 BesselK[1,z],{z,x,\[Infinity]}]/(2 x^6 BesselK[2,x])*)


(* ::Input:: *)
(*(*F\[Sigma][x_]=Piecewise[{{I\[Sigma][x],x<=400},{I\[Sigma][400],x>400}}];*)*)


(* ::Input:: *)
(*F\[Sigma][x_]=Piecewise[{{BesselK[4,x]/BesselK[2,x]+(6 BesselK[5,x])/(x BesselK[2,x]),x<=400},{1+12/x+78/x^2,x>400}}];*)


(* ::Input:: *)
(*(*\[CapitalDelta]\[Sigma]2[mB_,m0_,\[Lambda]_,x_]=(3 \[Lambda]^6 mB^4 F\[Sigma][x])/((512 \[Pi]^2) m0^6);*)*)


(* ::Input:: *)
(*\[CapitalDelta]\[Sigma]2[mB_,m0_,\[Lambda]_,x_]=(3 \[Lambda]^6 mB^4 F\[Sigma][x])/((1024 \[Pi]^2) m0^6);*)


(* ::Subsubsection:: *)
(*\[CapitalDelta]\[Sigma]1v = \[Sigma]v (N1qbar -> qq) - \[Sigma]v (N1q -> qbar qbar) [this is not used in the notebook]*)


(* ::Input:: *)
(*I\[Sigma]1[x_?NumericQ]:=NIntegrate[((z^2-x^2)^2 z^4 (z^4-x^4) (1-x^2/z^2) BesselK[1,z])/z^4,{z,x,\[Infinity]}]/(2 x^6 BesselK[2,x])*)


(* ::Input:: *)
(*F\[Sigma]1[x_]=Piecewise[{{I\[Sigma]1[x],x<=400},{I\[Sigma]1[400]*(400/x),x>400}}];*)


(* ::Input:: *)
(*\[CapitalDelta]\[Sigma]1[mB_,m0_,\[Lambda]_,x_]=-((3 \[Lambda]^6 mB^4 F\[Sigma]1[x])/((512 \[Pi]^2) m0^6));*)


(* ::Input:: *)
(*Iq[x_?NumericQ]:=NIntegrate[(z^2-x^2)^2 (8 z^2+x^2) BesselK[1,z],{z,x,\[Infinity]}]/(2 x^4 BesselK[2,x])*)


(* ::Input:: *)
(*Irq[x_?NumericQ]:=NIntegrate[(z^2-x^2)^2 (5 z^2+x^2) BesselK[1,z],{z,x,\[Infinity]}]/(2 x^4 BesselK[2,x])*)


(* ::Section:: *)
(*Boltzmann equations*)


(* ::Text:: *)
(*Here the role of the Majorana fermions N1 and N2 is taken by respectively the Gluino and the Bino.*)


(* ::Input:: *)
(*Yqeq=(45 3 7)/(16 \[Pi]^4 gstar);*)
(*gstar=110.;*)
(*Mpl=1.22 10^19;(*GeV*)*)
(*gB=1;*)
(*gg=1;*)
(*sHT[m\[Chi]_,x_]=(2 \[Pi]^2 Sqrt[gstar] Mpl m\[Chi])/((45 1.66) x);*)
(*YBeq[x_]=Piecewise[{{(45 gB x^2 BesselK[2,x])/(4 \[Pi]^4 gstar),x<=400},{(45 gB 400^2 BesselK[2,400])/(4 \[Pi]^4 gstar),x>400}}];*)
(*Ygeq[\[Xi]_,x_]=Piecewise[{{(45 gg x^2 \[Xi]^2 BesselK[2,\[Xi] x])/(4 \[Pi]^4 gstar),\[Xi] x<=400},{(45 gg 400^2 BesselK[2,400])/(4 \[Pi]^4 gstar),\[Xi] x>400}}];*)
(*HT[x_,m\[Chi]_]=(1.66 Sqrt[gstar] m\[Chi]^2)/(x^2 Mpl);*)
(*n\[Gamma]s=(45 Zeta[3])/(\[Pi]^4 3.6);*)


(* ::Input:: *)
(*\[Lambda]p=0.2;*)
(*mGG=80;*)
(*mBB=200;*)
(*m1d=3*10^5;*)
(*trial1=NDSolve[{*)
(*Derivative[1][YB][x]==-((\[CapitalGamma]r[mBB,m1d,\[Lambda]p,x] (YB[x]-YBeq[x]))/(x HT[x,mBB]))(*B-violating decay of Bino*)*)
(*-1/x sHT[mBB,x] \[Sigma]vrq[mBB,m1d,\[Lambda]p,x] Yqeq (YB[x]-YBeq[x])(*B-violating single annihilation*)*)
(*-(\[CapitalGamma]12[mBB,m1d,\[Lambda]p,x] (YB[x]-(YG[x] YBeq[x])/Ygeq[mGG/mBB,x]))/(x HT[x,mBB])(*decay into Gaugino: B->Gff*)*)
(*-1/x sHT[mBB,x] \[Sigma]vq[mBB,m1d,\[Lambda]p,x]Yqeq (YB[x]-(YG[x] YBeq[x])/Ygeq[mGG/mBB,x])(*scattering involving gaugino: Bf->Gf*)*)
(*-1/x sHT[mBB,x] \[Sigma]v12[mBB,m1d,\[Lambda]p,x] (YB[x] YG[x]-YBeq[x] Ygeq[mGG/mBB,x])(*coannihilation: BG->ff*)*)
(*-1/x 2 sHT[mBB,x] \[Sigma]vSM[mBB,m1d,\[Lambda]p,x] (YB[x]^2-YBeq[x]^2)(*pair aiihilation*),*)
(*Derivative[1][YG][x]==*)
(*-((\[CapitalGamma]r[mGG,m1d,\[Lambda]p,mGG/mBB x] (YG[x]-Ygeq[mGG/mBB,x]))/(x HT[x,mBB]))(*B-violating decay of Gaugino*)*)
(*-1/x sHT[mBB,x] \[Sigma]vrq[mGG,m1d,\[Lambda]p,(mGG x)/mBB] Yqeq (YG[x]-Ygeq[mGG/mBB,x])(*B-violating single annhilation*)*)
(*+(\[CapitalGamma]12[mBB,m1d,\[Lambda]p,x] (YB[x]-(YG[x] YBeq[x])/Ygeq[mGG/mBB,x]))/(x HT[x,mBB])(*production from Bino decay: B->Gff*)*)
(*+1/x sHT[mBB,x] \[Sigma]vq[mBB,m1d,\[Lambda]p,x]Yqeq (YB[x]-(YG[x] YBeq[x])/Ygeq[mGG/mBB,x])(*scattering involving Bino: Bf->Gf*)*)
(*-1/x sHT[mBB,x] \[Sigma]v12[mBB,m1d,\[Lambda]p,x] (YB[x] YG[x]-YBeq[x] Ygeq[mGG/mBB,x])(*cohannihilation: BG->ff*)*)
(*-1/x 2 sHT[mBB,x] \[Sigma]vSM[mGG,m1d,\[Lambda]p,(mGG x)/mBB] (YG[x]^2-Ygeq[mGG/mBB,x]^2)(*pair aiihilation*),*)
(*Derivative[1][Y\[CapitalDelta]BL][x]==(\[CapitalDelta]\[CapitalGamma][mBB,m1d,\[Lambda]p,x] (YB[x]-YBeq[x]))/(x HT[x,mBB])(*B-violating decay of Bino*)*)
(*+1/x sHT[mBB,x] Yqeq \[CapitalDelta]\[Sigma]2[mBB,m1d,\[Lambda]p,x] (YB[x]-(YG[x] YBeq[x])/Ygeq[mGG/mBB,x])(*scattering: Bf->Gf*)*)
(*-(3 Y\[CapitalDelta]BL[x] (3 \[CapitalGamma]r[mBB,m1d,\[Lambda]p,x] YBeq[x](*Bino decay*)+3 \[CapitalGamma]r[mGG,m1d,\[Lambda]p,(mGG x)/mBB] Ygeq[mGG/mBB,x](*Gluino decay*)))/((2 Yqeq) (x HT[x,mBB]))(*wash-out propto Y\[CapitalDelta]BL/Yq*)*)
(*-1/((2 Yqeq) x) 3 Y\[CapitalDelta]BL[x] sHT[mBB,x] (\[Sigma]vrq[mBB,m1d,\[Lambda]p,x] Yqeq (YB[x]+2 YBeq[x])(*Bino annihilation*)+\[Sigma]vrq[mGG,m1d,\[Lambda]p,(mGG x)/mBB] Yqeq (YG[x]+2 Ygeq[mGG/mBB,x])(*Gluino annihilation*)),*)
(*YB[0.01]==YBeq[0.01],YG[0.01]==Ygeq[mGG/mBB,0.01],Y\[CapitalDelta]BL[0.01]==0.0},{YB,YG,Y\[CapitalDelta]BL},{x,0.01,10^3},MaxSteps->\[Infinity],MaxStepSize->0.1]*)


(* ::Input:: *)
(*LogLogPlot[{YB[x]/.trial1,YG[x]/.trial1,Y\[CapitalDelta]BL[x]*10^10/.trial1},{x,0.01,1000},PlotStyle->{Red,Blue,Magenta},PlotRange->{{0.1,1000},{10^-12,10}}]*)


(* ::Input:: *)
(*LowT[\[Lambda]p_,mGG_,mBB_,m1d_,tin_,tfin_,maxstepsize_]:=NDSolve[{*)
(*Derivative[1][YB][x]==-((\[CapitalGamma]r[mBB,m1d,\[Lambda]p,x] (YB[x]-YBeq[x]))/(x HT[x,mBB]))(*B-violating decay of Bino*)*)
(*-1/x sHT[mBB,x] \[Sigma]vrq[mBB,m1d,\[Lambda]p,x] Yqeq (YB[x]-YBeq[x])(*B-violating single annihilation*)*)
(*-(\[CapitalGamma]12[mBB,m1d,\[Lambda]p,x] (YB[x]-(YG[x] YBeq[x])/Ygeq[mGG/mBB,x]))/(x HT[x,mBB])(*decay into Gaugino: B->Gff*)*)
(*-1/x sHT[mBB,x] \[Sigma]vq[mBB,m1d,\[Lambda]p,x]Yqeq (YB[x]-(YG[x] YBeq[x])/Ygeq[mGG/mBB,x])(*scattering involving gaugino: Bf->Gf*)*)
(*-1/x sHT[mBB,x] \[Sigma]v12[mBB,m1d,\[Lambda]p,mGG/mBB,x] (YB[x] YG[x]-YBeq[x] Ygeq[mGG/mBB,x])(*coannihilation: BG->ff*)*)
(*-1/x 2 sHT[mBB,x] \[Sigma]vSM[mBB,m1d,\[Lambda]p,x] (YB[x]^2-YBeq[x]^2)(*pair aiihilation*),*)
(*Derivative[1][YG][x]==*)
(*-((\[CapitalGamma]r[mGG,m1d,\[Lambda]p,x] (YG[x]-Ygeq[mGG/mBB,x]))/(x HT[x,mBB]))(*B-violating decay of Gaugino*)*)
(*-1/x sHT[mBB,x] \[Sigma]vrq[mBB,m1d,\[Lambda]p,(mGG x)/mBB] Yqeq (YG[x]-Ygeq[mGG/mBB,x])(*B-violating single annhilation*)*)
(*+(\[CapitalGamma]12[mBB,m1d,\[Lambda]p,x] (YB[x]-(YG[x] YBeq[x])/Ygeq[mGG/mBB,x]))/(x HT[x,mBB])(*production from Bino decay: B->Gff*)*)
(*+1/x sHT[mBB,x] \[Sigma]vq[mBB,m1d,\[Lambda]p,x]Yqeq (YB[x]-(YG[x] YBeq[x])/Ygeq[mGG/mBB,x])(*scattering involving Bino: Bf->Gf*)*)
(*-1/x sHT[mBB,x] \[Sigma]v12[mBB,m1d,\[Lambda]p,mGG/mBB,x] (YB[x] YG[x]-YBeq[x] Ygeq[mGG/mBB,x])(*cohannihilation: BG->ff*)*)
(*-1/x 2 sHT[mBB,x] \[Sigma]vSM[mGG,m1d,\[Lambda]p,(mGG x)/mBB] (YG[x]^2-Ygeq[mGG/mBB,x]^2)(*pair aiihilation*),*)
(*Derivative[1][Y\[CapitalDelta]BL][x]==(\[CapitalDelta]\[CapitalGamma][mBB,m1d,\[Lambda]p,x] (YB[x]-YBeq[x]))/(x HT[x,mBB])(*B-violating decay of Bino*)*)
(*+1/x sHT[mBB,x] Yqeq \[CapitalDelta]\[Sigma]2[mBB,m1d,\[Lambda]p,x] (YB[x]-(YG[x] YBeq[x])/Ygeq[mGG/mBB,x])(*scattering: Bf->Gf*)*)
(*-(3 Y\[CapitalDelta]BL[x] (3 \[CapitalGamma]r[mBB,m1d,\[Lambda]p,x] YBeq[x](*Bino decay*)+3 \[CapitalGamma]r[mGG,m1d,\[Lambda]p,(mGG x)/mBB] Ygeq[mGG/mBB,x](*Gluino decay*)))/((2 Yqeq) (x HT[x,mBB]))(*wash-out propto Y\[CapitalDelta]BL/Yq*)*)
(*-1/((2 Yqeq) x) 3 Y\[CapitalDelta]BL[x] sHT[mBB,x] (\[Sigma]vrq[mBB,m1d,\[Lambda]p,x] Yqeq (YB[x]+2 YBeq[x])(*Bino annihilation*)+\[Sigma]vrq[mBB,m1d,\[Lambda]p,(mGG x)/mBB] Yqeq (YG[x]+2 Ygeq[mGG/mBB,x])(*Gluino annihilation*)),*)
(*YB[0.01]==YBeq[0.01],YG[0.01]==Ygeq[mGG/mBB,0.01],Y\[CapitalDelta]BL[0.01]==0.0},{YB,YG,Y\[CapitalDelta]BL},{x,tin,tfin},MaxSteps->\[Infinity],MaxStepSize->maxstepsize]*)


(* ::Input:: *)
(*trial1=LowT[0.2,80,200,3*10^5,0.01,10^3,0.1]*)


(* ::Input:: *)
(*Y\[CapitalDelta]BL[300]/.trial1*)


(* ::Input:: *)
(*p1=LogLogPlot[{YB[x]/.trial1,YG[x]/.trial1,Y\[CapitalDelta]BL[x]*10^10/.trial1},{x,0.01,1000},PlotStyle->{Red,Blue,Magenta},PlotRange->{{0.1,1000},{10^-12,10}}]*)


(* ::Input:: *)
(*Y\[CapitalDelta]BL[10^5]/.LowT[0.05,80,200,3*10^5,0.01,10^5,Automatic]*)


(* ::Chapter:: *)
(*Gravitino DM and low-scale baryogenesis*)


(* ::Section:: *)
(*Boltzmann equations*)


(* ::Input:: *)
(*\[CapitalGamma]\[Phi][Tend_]=Sqrt[Pi^2*gR[Log[Tend]]/90]*Tend^2/Mpl;*)
(*htagliato=6.58 10^(-25);*)
(*AI[Tend_]=1/Tend;*)
(*\[CapitalLambda][Tend_]=Tend;*)
(*Tscal=10^6;*)
(*TT=10^6;*)
(*(*TR=1;*)*)
(*m\[Phi]=10^6;*)
(*(*BxB=10^-3;*)*)
(*BxG=0.;*)
(*Neq[y_,mdm_]=Piecewise[{{(mdm^2 y BesselK[2,mdm/y])/(2 \[Pi]^2),mdm<=200 y},{(mdm^3 BesselK[2,200])/((2 \[Pi]^2) 200),mdm>200 y}}];*)
(*(*Neq[y_,mdm_]=N[1/(2*Pi^2)*mdm^2*y*BesselK[2,mdm/y]];*)*)
(*Neq[1,1000]//N*)
(*\[Rho]R[y_]=Pi^2/90*gR[Log[y]]*y^4;*)
(*radeq[x_,y_]=Piecewise[{{N[(x/y)^2*BesselK[2,x]/BesselK[2,y]],x<=300},{(x/y)^2*BesselK[2,300],x>300}}];*)
(*radeq[1000,0.3*1000]*)
(*NSMeq[y_]=2/(2*Pi^2)*y^3;*)


(* ::Input:: *)
(*\[Lambda]p=0.04;*)
(*mGG=80.;*)
(*mBB=200.;*)
(*m1d=3 10^5;*)
(**)
(*BxB=1.;*)
(*TR=50.;*)
(*trialNT1=NDSolve[{Derivative[1][\[CapitalPhi]][a]==-((\[CapitalGamma]\[Phi][TR] Sqrt[a] AI[TT]^(3/2) \[CapitalPhi][a])/(Sqrt[1/(3 Mpl^2)] \[Sqrt](mBB XB[a]+mGG XG[a]+1/90 (\[Pi]^2 gR[Log[T[a] Tscal]]) (T[a] Tscal)^4 (a AI[TT])^3+\[CapitalLambda][TT] \[CapitalPhi][a] Mpl))),Derivative[1][XB][a]==-((\[Sigma]vSM[mBB,m1d,\[Lambda]p,mBB/(T[a] Tscal)] a^(-5/2) AI[TT]^(-3/2) (XB[a]^2-Neq[T[a] Tscal,mBB]^2 (a AI[TT])^6))/(Sqrt[1/(3 Mpl^2)] \[Sqrt](mBB XB[a]+mGG XG[a]+1/90 (\[Pi]^2 gR[Log[T[a] Tscal]]) (T[a] Tscal)^4 (a AI[TT])^3+\[CapitalLambda][TT] \[CapitalPhi][a] Mpl)))-(\[Sigma]vrq[mBB,m1d,\[Lambda]p,mBB/(T[a] Tscal)] a^(-5/2) AI[TT]^(-3/2) NSMeq[T[a] Tscal] (a AI[TT])^3 (XB[a]-Neq[T[a] Tscal,mBB] (a AI[TT])^3))/(Sqrt[1/(3 Mpl^2)] \[Sqrt](mBB XB[a]+mGG XG[a]+1/90 (\[Pi]^2 gR[Log[T[a] Tscal]]) (T[a] Tscal)^4 (a AI[TT])^3+\[CapitalLambda][TT] \[CapitalPhi][a] Mpl))-(\[Sigma]vq[mBB,m1d,\[Lambda]p,mBB/(T[a] Tscal)] a^(-5/2) AI[TT]^(-3/2)  NSMeq[T[a] Tscal] (a AI[TT])^3 (XB[a]-XG[a] radeq[mBB/(T[a] Tscal),mGG/(T[a] Tscal)](*(Neq[T[a] Tscal,mBB] (a AI[TT])^3)/(Neq[T[a] Tscal,mGG] (a AI[TT])^3)*)))/(Sqrt[1/(3 Mpl^2)] \[Sqrt](mBB XB[a]+mGG XG[a]+1/90 (\[Pi]^2 gR[Log[T[a] Tscal]]) (T[a] Tscal)^4 (a AI[TT])^3+\[CapitalLambda][TT] \[CapitalPhi][a] Mpl))-(\[Sigma]v12[mBB,m1d,\[Lambda]p,mBB/(T[a] Tscal)] a^(-5/2) AI[TT]^(-3/2) (XB[a] XG[a]-Neq[T[a] Tscal,mGG] Neq[T[a] Tscal,mBB] (a AI[TT])^6))/(Sqrt[1/(3 Mpl^2)] \[Sqrt](mBB XB[a]+mGG XG[a]+1/90 (\[Pi]^2 gR[Log[T[a] Tscal]]) (T[a] Tscal)^4 (a AI[TT])^3+\[CapitalLambda][TT] \[CapitalPhi][a] Mpl))-(\[CapitalGamma]r[mBB,m1d,\[Lambda]p,mBB/(T[a] Tscal)] Sqrt[a] AI[TT]^(3/2) (XB[a]-Neq[T[a] Tscal,mBB] (a AI[TT])^3))/(Sqrt[1/(3 Mpl^2)] \[Sqrt](mBB XB[a]+mGG XG[a]+1/90 (\[Pi]^2 gR[Log[T[a] Tscal]]) (T[a] Tscal)^4 (a AI[TT])^3+\[CapitalLambda][TT] \[CapitalPhi][a] Mpl))-(\[CapitalGamma]12[mBB,m1d,\[Lambda]p,mBB/(T[a] Tscal)] Sqrt[a] AI[TT]^(3/2) (XB[a]-XG[a] radeq[mBB/(T[a] Tscal),mGG/(T[a] Tscal)](*(Neq[T[a] Tscal,mBB] (a AI[TT])^3)/(Neq[T[a] Tscal,mGG] (a AI[TT])^3)*)))/(Sqrt[1/(3 Mpl^2)] \[Sqrt](mBB XB[a]+mGG XG[a]+1/90 (\[Pi]^2 gR[Log[T[a] Tscal]]) (T[a] Tscal)^4 (a AI[TT])^3+\[CapitalLambda][TT] \[CapitalPhi][a] Mpl))+(\[CapitalLambda][TT] Sqrt[a] AI[TT]^(3/2) BxB \[CapitalGamma]\[Phi][TR] \[CapitalPhi][a] Mpl)/(m\[Phi] (Sqrt[1/(3 Mpl^2)] \[Sqrt](XB[a] mBB+XG[a] mGG+1/90 (\[Pi]^2 gR[Log[T[a] Tscal]]) (T[a] Tscal)^4 (a AI[TT])^3+\[CapitalLambda][TT] \[CapitalPhi][a] Mpl))),Derivative[1][XG][a]==-((\[Sigma]vSM[mGG,m1d,\[Lambda]p,mGG/(T[a] Tscal)] a^(-5/2) AI[TT]^(-3/2) (XG[a]^2-Neq[T[a] Tscal,mGG]^2 (a AI[TT])^6))/(Sqrt[1/(3 Mpl^2)] \[Sqrt](mBB XB[a]+mGG XG[a]+1/90 (\[Pi]^2 gR[Log[T[a] Tscal]]) (T[a] Tscal)^4 (a AI[TT])^3+\[CapitalLambda][TT] \[CapitalPhi][a] Mpl)))-(\[Sigma]vrq[mGG,m1d,\[Lambda]p,mGG/(T[a] Tscal)] a^(-5/2) AI[TT]^(-3/2) NSMeq[T[a] Tscal] (a AI[TT])^3 (XG[a]-Neq[T[a] Tscal,mGG] (a AI[TT])^3))/(Sqrt[1/(3 Mpl^2)] \[Sqrt](mBB XB[a]+mGG XG[a]+1/90 (\[Pi]^2 gR[Log[T[a] Tscal]]) (T[a] Tscal)^4 (a AI[TT])^3+\[CapitalLambda][TT] \[CapitalPhi][a] Mpl))+(\[Sigma]vq[mBB,m1d,\[Lambda]p,mBB/(T[a] Tscal)] a^(-5/2) AI[TT]^(-3/2) NSMeq[T[a] Tscal] (a AI[TT])^3 (XB[a]-XG[a] radeq[mBB/(T[a] Tscal),mGG/(T[a] Tscal)](*(Neq[T[a] Tscal,mBB] (a AI[TT])^3)/(Neq[T[a] Tscal,mGG] (a AI[TT])^3)*)))/(Sqrt[1/(3 Mpl^2)] \[Sqrt](mBB XB[a]+mGG XG[a]+1/90 (\[Pi]^2 gR[Log[T[a] Tscal]]) (T[a] Tscal)^4 (a AI[TT])^3+\[CapitalLambda][TT] \[CapitalPhi][a] Mpl))-(\[Sigma]v12[mBB,m1d,\[Lambda]p,mBB/(T[a] Tscal)] a^(-5/2) AI[TT]^(-3/2) (XB[a] XG[a]-Neq[T[a] Tscal,mGG] Neq[T[a] Tscal,mBB] (a AI[TT])^6))/(Sqrt[1/(3 Mpl^2)] \[Sqrt](mBB XB[a]+mGG XG[a]+1/90 (\[Pi]^2 gR[Log[T[a] Tscal]]) (T[a] Tscal)^4 (a AI[TT])^3+\[CapitalLambda][TT] \[CapitalPhi][a] Mpl))-(\[CapitalGamma]r[mGG,m1d,\[Lambda]p,mGG/(T[a] Tscal)] Sqrt[a] AI[TT]^(3/2) (XG[a]-Neq[T[a] Tscal,mGG] (a AI[TT])^3))/(Sqrt[1/(3 Mpl^2)] \[Sqrt](mBB XB[a]+mGG XG[a]+1/90 (\[Pi]^2 gR[Log[T[a] Tscal]]) (T[a] Tscal)^4 (a AI[TT])^3+\[CapitalLambda][TT] \[CapitalPhi][a] Mpl))+(\[CapitalGamma]12[mBB,m1d,\[Lambda]p,mBB/(T[a] Tscal)] Sqrt[a] AI[TT]^(3/2) (XB[a]-XG[a] radeq[mBB/(T[a] Tscal),mGG/(T[a] Tscal)](*(Neq[T[a] Tscal,mBB] (a AI[TT])^3)/(Neq[T[a] Tscal,mGG] (a AI[TT])^3)*)))/(Sqrt[1/(3 Mpl^2)] \[Sqrt](mBB XB[a]+mGG XG[a]+1/90 (\[Pi]^2 gR[Log[T[a] Tscal]]) (T[a] Tscal)^4 (a AI[TT])^3+\[CapitalLambda][TT] \[CapitalPhi][a] Mpl))+(\[CapitalLambda][TT] Sqrt[a] AI[TT]^(3/2) BxG \[CapitalGamma]\[Phi][TR] \[CapitalPhi][a] Mpl)/(m\[Phi] (Sqrt[1/(3 Mpl^2)] \[Sqrt](XB[a] mBB+XG[a] mGG+(1/90 (\[Pi]^2 gR[Log[T[a] Tscal]]) (T[a] Tscal)^4 (a AI[TT])^3+\[CapitalLambda][TT] \[CapitalPhi][a] Mpl)))),*)
(**)
(*(*(T^\[Prime])[a]==(dgR[T[a]]*T[a]/(4*gR[Log[T[a]]Tscal])+1)^(-1)*gS[Log[T[a]] Tscal]/gR[Log[T[a]] Tscal](-(T[a]/a)+1/(3/45 (2 \[Pi]^2) gS[Log[T[a] Tscal]] (T[a] Tscal)^3)(a^(-5/2) AI[TT]^(-3/2))/(Sqrt[1/(3 Mpl^2)] Sqrt[mBB XB[a]+mGG XG[a]+1/90 (\[Pi]^2 gR[Log[T[a] Tscal]]) (T[a] Tscal)^4 (a AI[TT])^3+\[CapitalLambda][TT] \[CapitalPhi][a] Mpl])((1-(mBB*BxB+mGG*BxG)/m\[Phi])\[CapitalGamma]\[Phi][TR]*\[CapitalPhi][a]*\[CapitalLambda][TT]*)
(*+1/(a^3 AI[TT]^3)(mBB*\[Sigma]vSM[mBB,m1d,\[Lambda]p,mBB/(T[a] Tscal)](XB[a]^2-Neq[T[a] Tscal,mBB]^2 (a AI[TT])^6)*)
(*+mGG*\[Sigma]vSM[mGG,m1d,\[Lambda]p,mGG/(T[a] Tscal)](XG[a]^2-Neq[T[a] Tscal,mGG]^2 (a AI[TT])^6)*)
(*+mBB*\[Sigma]vrq[mBB,m1d,\[Lambda]p,mBB/(T[a] Tscal)]*NSMeq[T[a] Tscal] (a AI[TT])^3 (XB[a]-Neq[T[a] Tscal,mBB] (a AI[TT])^3)*)
(*+mGG*\[Sigma]vrq[mGG,m1d,\[Lambda]p,mGG/(T[a] Tscal)]*NSMeq[T[a] Tscal] (a AI[TT])^3 (XG[a]-Neq[T[a] Tscal,mGG] (a AI[TT])^3)*)
(*+(mBB+mGG)*\[Sigma]vq[mBB,m1d,\[Lambda]p,mBB/(T[a] Tscal)](XB[a]-(XG[a] (Neq[T[a] Tscal,mBB] (a AI[TT])^3))/(Neq[T[a] Tscal,mGG] (a AI[TT])^3))*)
(*+mBB*\[Sigma]v12[mBB,m1d,\[Lambda]p,mBB/(T[a] Tscal)]  (XB[a] XG[a]-Neq[T[a] Tscal,mGG] Neq[T[a] Tscal,mBB] (a AI[TT])^6)))),*)*)
(**)
(*Derivative[1][T][a]==1/(1+((T[a] Tscal) dgR[T[a] Tscal])/(4 gR[Log[T[a] Tscal]])) (-((gS[Log[T[a] Tscal]] T[a])/(gR[Log[T[a] Tscal]] a))+(gS[Log[T[a] Tscal]] \[CapitalGamma]\[Phi][TR] \[CapitalLambda][TT] a^(-5/2) AI[TT]^(-3/2) \[CapitalPhi][a] Mpl)/(3/45 gR[Log[T[a] Tscal]] ((2 \[Pi]^2) gS[Log[T[a] Tscal]] (T[a] Tscal)^3 (Sqrt[1/(3 Mpl^2)] \[Sqrt](mBB XB[a]+mGG XG[a]+1/90 (\[Pi]^2 gR[Log[T[a] Tscal]]) (T[a] Tscal)^4 (a AI[TT])^3+\[CapitalLambda][TT] \[CapitalPhi][a] Mpl))) Tscal)),*)
(*Derivative[1][N\[CapitalDelta]BL][a]==(\[CapitalDelta]\[CapitalGamma][mBB,m1d,\[Lambda]p,mBB/(T[a] Tscal)] (XB[a]-Neq[T[a] Tscal,mBB] (a AI[TT])^3) Sqrt[a] AI[TT]^(3/2))/(Sqrt[1/(3 Mpl^2)] \[Sqrt](mBB XB[a]+mGG XG[a]+1/90 (\[Pi]^2 gR[Log[T[a] Tscal]]) (T[a] Tscal)^4 (a AI[TT])^3+\[CapitalLambda][TT] \[CapitalPhi][a] Mpl))*)
(*+(a^(-5/2) AI[TT]^(-3/2) (NSMeq[T[a] Tscal] (a AI[TT])^3) \[CapitalDelta]\[Sigma]2[mBB,m1d,\[Lambda]p,mBB/(T[a] Tscal)] (XB[a]-XG[a] radeq[mBB/(T[a] Tscal),mGG/(T[a] Tscal)]))/(Sqrt[1/(3 Mpl^2)] \[Sqrt](mBB XB[a]+mGG XG[a]+1/90 (\[Pi]^2 gR[Log[T[a] Tscal]]) (T[a] Tscal)^4 (a AI[TT])^3+\[CapitalLambda][TT] \[CapitalPhi][a] Mpl))*)
(*-(3 N\[CapitalDelta]BL[a] Sqrt[a] AI[TT]^(3/2) (3 \[CapitalGamma]r[mBB,m1d,\[Lambda]p,mBB/(T[a] Tscal)] Neq[T[a] Tscal,mBB] (a AI[TT])^3+3 \[CapitalGamma]r[mGG,m1d,\[Lambda]p,mGG/(T[a] Tscal)] Neq[T[a] Tscal,mGG] (a AI[TT])^3))/((2 NSMeq[T[a] Tscal] (a AI[TT])^3) (Sqrt[1/(3 Mpl^2)] \[Sqrt](mBB XB[a]+mGG XG[a]+1/90 (\[Pi]^2 gR[Log[T[a] Tscal]]) (T[a] Tscal)^4 (a AI[TT])^3+\[CapitalLambda][TT] \[CapitalPhi][a] Mpl)))*)
(*-((3 N\[CapitalDelta]BL[a] a^(-5/2) AI[TT]^(-3/2))/(2(Sqrt[1/(3 Mpl^2)] \[Sqrt](mBB XB[a]+mGG XG[a]+1/90 (\[Pi]^2 gR[Log[T[a] Tscal]]) (T[a] Tscal)^4 (a AI[TT])^3+\[CapitalLambda][TT] \[CapitalPhi][a] Mpl))))(\[Sigma]vrq[mBB,m1d,\[Lambda]p,mBB/(T[a] Tscal)]  (XB[a]+2 Neq[T[a] Tscal,mBB] (a AI[TT])^3)+\[Sigma]vrq[mGG,m1d,\[Lambda]p,mGG/(Tscal T[a])] (XG[a]+2 Neq[T[a] Tscal,mGG] (a AI[TT])^3)),\[CapitalPhi][1]==(m\[Phi]^2 Mpl AI[TT]^3)/(2 \[CapitalLambda][TT])(*(10 \[Rho]R[10^6] AI[TT]^3)/(Mpl \[CapitalLambda][TT])*),XB[1]==0.0,XG[1]==0.0,T[1]==10^6/Tscal,N\[CapitalDelta]BL[1]==0.0},{\[CapitalPhi],XB,XG,T,N\[CapitalDelta]BL},{a,1,10^18},MaxSteps->\[Infinity],MaxStepSize->10^12]*)


(* ::Input:: *)
(*LogLogPlot[{\[CapitalPhi][x]/.trialNT1,XB[x]/.trialNT1,XG[x]/.trialNT1,T[x]/.trialNT1,N\[CapitalDelta]BL[x]/.trialNT1},{x,1,10^19},PlotStyle->{{Red,Thickness[0.006]},{Dashed,Blue,Thickness[0.006]},Green,Pink, Purple},PlotRange->{{1,10^19},{10^-5,10^30}}]*)


(* ::Input:: *)
(*LogLogPlot[{XB[x]/.trialNT1,Neq[T[x]*Tscal,mBB]*(x*AI[TT])^3/.trialNT1},{x,1,10^19},PlotStyle->{{Red,Thickness[0.006]},{Dashed,Blue,Thickness[0.006]}},PlotRange->{{1,10^19},{10^-5,10^30}}]*)


(* ::Input:: *)
(*(T[10^8]/.trialNT1)*Tscal*)


(* ::Input:: *)
(*pNT1=LogLogPlot[{XB[x]/.trialNT1,XG[x]/.trialNT1,N\[CapitalDelta]BL[x]*10^10/.trialNT1,(\[CapitalPhi][x]*Mpl)/.trialNT1},{x,1,10^10},PlotStyle->{Red,Blue,{Dashed,Magenta},{DotDashed,Purple}},PlotRange->{{1,10^10},{10^-15,10^8}}]*)


(* ::Input:: *)
(*XB[10]/.trialNT1*)


(* ::Input:: *)
(*T[5.98 10^6]*Tscal/.trialNT1*)


(* ::Input:: *)
(*(T[5]/.trialNT1)[[1]]*)


(* ::Input:: *)
(*Neq[0.2*Tscal,mBB]*(5*AI[TT])^3*)


(* ::Input:: *)
(*XB[5.98*10^6]/.trialNT1*)


(* ::Input:: *)
(*Neq[2.7,mBB]*(5.98*10^6*AI[TT])^3*)


(* ::Input:: *)
(*T[10^6]/.trialNT1*)


(* ::Input:: *)
(*LogLogPlot[{Tscal*T[x]/.trialNT1},{x,1,5.9 10^6},PlotStyle->{Red,Blue,{Dashed,Magenta},{DotDashed,Purple}},PlotRange->{{1,5.98*10^6},{10^-15,10^6}}]*)


(* ::Input:: *)
(*\[CapitalPhi][1]/.trialNT1*)


(* ::Title:: *)
(*SUSY realization*)


(* ::Text:: *)
(*R-parity violation is explicitly enforced int eh SUSY Lagrangian, in order to ensure B and/or L numbre violation. Two states are needed to generate a CP-asymmetry, namely a WIMP-like state and a lighter state. In our case, these roles are played by MSSM gauginos. The other supersymmetric states are assumed to be at a much higher scale.*)


(* ::Chapter:: *)
(*Bino-Gluino case*)


(* ::Text:: *)
(**)
(*Direct baryogenesis scenario, since it features a B-violating operator.*)
(*Bino = NLSP*)
(*Gluino = LSP*)
(*(+ possibly a gravitino DM candidate)*)


(* ::Text:: *)
(*The CP asymmetry \[Epsilon]CP can be expressed as*)
(*\!\(TraditionalForm\`\**)
(*SubscriptBox["\[Epsilon]", *)
(*StyleBox["CP",*)
(*FontSlant->"Plain"]] == \**)
(*FractionBox[*)
(*SubscriptBox["\[CapitalDelta]\[CapitalGamma]", *)
(*StyleBox["dec",*)
(*FontSlant->"Plain"]], *)
(*SubscriptBox["\[CapitalGamma]", *)
(*StyleBox[*)
(*RowBox[{"tot", ",", "dec"}],*)
(*FontSlant->"Plain"]]] + \**)
(*FractionBox[*)
(*SubscriptBox["\[CapitalDelta]\[CapitalGamma]", *)
(*StyleBox["ann",*)
(*FontSlant->"Plain"]], *)
(*SubscriptBox["\[CapitalGamma]", *)
(*StyleBox[*)
(*RowBox[{"tot", ",", "ann"}],*)
(*FontSlant->"Plain"]]]\)*)
(*where \[CapitalDelta]\[CapitalGamma] are differences between B-violating processes (annihilation or decay) and they CP conjugates.*)
(**)
(*The following expressions are presented in the limit of absence of flavor violation and degenerate squark masses, msq. We call \[Xi]=mG/mB*)


(* ::Section:: *)
(*Thermal averages*)


(* ::Text::RGBColor[1., 0., 0.]:: *)
(*What is the extra factor n? And why is it set to 1/3?*)


(* ::Text:: *)
(*Where do these values come from?*)


(* ::Input:: *)
(*\[Alpha]1=(0.4)^2/(4*Pi);*)
(*\[Alpha]2=(0.65)^2/(4*Pi);*)
(*\[Alpha]s=0.118;*)


(* ::Subsubsection:: *)
(*Kinematic functions*)


(* ::Input:: *)
(*Kh1[y_]=(1-8 y+8 y^3-y^4-12 y^2 Log[y]); (*f2 or F*)*)
(*Kh2[y_]=(1-6 y+3 y^2+2 y^3-6 y^2 Log[y]);*)
(*Kh3[y_]=(1-y)^5;(*f1*)*)


(* ::Input:: *)
(*Table[y*Kh1[y^2],{y,0.1,0.9,0.05}]*)


(* ::Subsection:: *)
(*RPC anihilation processes*)


(* ::Text:: *)
(*\[Sigma]v(BB -> SM SM) = \[Sigma]v(BB -> HH) + \[Sigma]v(BB -> ffbar)*)


(* ::Subsubsection:: *)
(*Pair annihilation: BB -> HH*)


(* ::Input:: *)
(*Clear[A]*)


(* ::Input:: *)
(*A[x_?NumericQ]:=NIntegrate[z (z^2-4 x^2)^(3/2) BesselK[1,z],{z,2 x,\[Infinity]}]*)


(* ::Input:: *)
(*\[Sigma]vHH[x_,\[Mu]_]=Piecewise[{{(\[Alpha]1^2 \[Pi] A[x])/((32 x^4 BesselK[2,x]^2) \[Mu]^2),x<=300},{(\[Alpha]1^2 \[Pi] 12)/(32 x \[Mu]^2),x>300}}];*)


(* ::Subsubsection:: *)
(*Pair annihilation: BB -> ffbar*)


(* ::Text:: *)
(*In overleaf , there's a factor 3\[Pi]  less.*)
(*Also, I don't understand the second part of the piecewise*)


(* ::Input:: *)
(*Series[(BesselK[3,x]/BesselK[2,x])^2-(BesselK[1,x]/BesselK[2,x])^2,{x,0,1}]*)


(* ::Input:: *)
(*\[Sigma]vBff[x_,m1_,msq_]=Piecewise[{{(3 16 \[Pi] \[Alpha]1^2 m1^2 ((BesselK[3,x]/BesselK[2,x])^2-(BesselK[1,x]/BesselK[2,x])^2))/(27 msq^4),x<=100},{(24 16 \[Pi] \[Alpha]1^2 m1^2)/(27 msq^4 x),x>100}}];*)


(* ::Input:: *)
(*\[Sigma]vBff[8,1000,10^6]*)


(* ::Subsubsection:: *)
(*Single annihilations: BG -> qqbar*)


(* ::Text:: *)
(*Why is I2 defined like this, rather than as in the overleaf?*)


(* ::Input:: *)
(*I2[x_?NumericQ,y_?NumericQ]:=NIntegrate[Sqrt[z^2-(x+y)^2] Sqrt[z^2-(x-y)^2] (2 z^4+(x^2+y^2) z^2-(x^2-y^2)^2) BesselK[1,z],{z,x+y,\[Infinity]}]/(x^6 BesselK[2,x] BesselK[2,y])*)


(* ::Input:: *)
(*Clear[\[Sigma]vBq]*)


(* ::Input:: *)
(*\[Sigma]vBq[x_,m1_,m3_,msq_]=Piecewise[{{(16 \[Pi] \[Alpha]1 \[Alpha]s m1^2 I2[x,(m3 x)/m1])/(27 msq^4 8),x (1+m3/m1)<=700},{(16 \[Pi] \[Alpha]1 \[Alpha]s m1^2 I2[700/(1+m3/m1),(m3 700)/(m1 (1+m3/m1))])/(27 msq^4 8),(x m3)/m1>700}}];*)


(* ::Input:: *)
(*\[Sigma]vBq[500,1000,400,10^6]*)


(* ::Subsubsection:: *)
(*Single annihilation: Bq -> Gqbar*)


(* ::Text:: *)
(*Why is I5 defined like this, rather than as in the overleaf?*)


(* ::Input:: *)
(*I5[x_?NumericQ,y_?NumericQ]:=1/(x^4*BesselK[2,x])*NIntegrate[(z^2-y^2)/z^2*(z^2-x^2)^2*(z^2-y^2)*(y^2*(2*x^2+z^2)+z^2*(8*z^2+x^2))/z^4*BesselK[1,z],{z,x,Infinity}]*)


(* ::Input:: *)
(*\[Sigma]vBGq[x_,m1_,m3_,msq_]=Piecewise[{{(4 \[Pi] \[Alpha]1 \[Alpha]s m1^2 I5[x,(m3 x)/m1])/(27 msq^4 8),x<=500},{(4 \[Pi] \[Alpha]1 \[Alpha]s m1^2 I5[500,(m3 500)/m1])/(27 msq^4 8),x>500}}];*)


(* ::Input:: *)
(*\[Sigma]vBGq[200,1000,400,10^6]*)


(* ::Subsection:: *)
(*RPV annihilation*)


(* ::Subsubsection:: *)
(*Single annihilation: Bu -> dbar dbar, Bd -> ubar dbar*)


(* ::Input:: *)
(*Series[BesselK[4,1/y]/BesselK[2,1/y],{y,0,2}]*)


(* ::Text:: *)
(*Why 54? In overleaf it's 3*)


(* ::Input:: *)
(*(*\[Xi]=mG/mB*)*)


(* ::Input:: *)
(*\[Sigma]vBV[x_,m1_,\[Xi]_,msq_,\[Lambda]_,n_]=Piecewise[{{(n \[Alpha]1 \[Lambda]^2 m1^2 \[Xi]^2 ((5 BesselK[4,\[Xi] x])/BesselK[2,\[Xi] x]+1))/(54 msq^4),x \[Xi]<=100},{(n \[Alpha]1 \[Lambda]^2 m1^2 \[Xi]^2 (5 (1+6/(\[Xi] x)+15/(\[Xi] x)^2)+1))/(54 msq^4),\[Xi] x>100}}];*)


(* ::Subsection:: *)
(*Decays*)


(* ::Subsubsection:: *)
(*RPV decay rate: B -> udd or ubar dbar dbar*)


(* ::Input:: *)
(*Series[BesselK[1,1/y]/BesselK[2,1/y],{y,0,1}]*)


(* ::Input:: *)
(*\[CapitalGamma]BV[\[Lambda]_,m1_,\[Xi]_,msq_,n_,q_,x_]=Piecewise[{{(Sqrt[4 \[Pi] \[Alpha]1]^2 q^2 \[Lambda]^2 n (m1 \[Xi])^5 BesselK[1,\[Xi] x])/((128 \[Pi]^3) msq^4 BesselK[2,\[Xi] x]),x \[Xi]<=100},{(Sqrt[4 \[Pi] \[Alpha]1]^2 q^2 \[Lambda]^2 n (m1 \[Xi])^5)/((128 \[Pi]^3) msq^4),x \[Xi]>100}}];*)


(* ::Subsubsection:: *)
(*RPC decay rate: B -> G f fbar*)


(* ::Input:: *)
(*\[CapitalGamma]bbg[m1_,m3_,msq_,n_,q_,x_]=Piecewise[{{(\[Alpha]s Sqrt[4 \[Pi] \[Alpha]1]^2 q^2 n m1^5 (Kh1[m3^2/m1^2]+(2 m3 Kh2[m3^2/m1^2])/m1) BesselK[1,x])/((256 \[Pi]^2) msq^4 BesselK[2,x]),x<=100},{(\[Alpha]s Sqrt[4 \[Pi] \[Alpha]1]^2 q^2 n m1^5 (Kh1[m3^2/m1^2]+(2 m3 Kh2[m3^2/m1^2])/m1))/((256 \[Pi]^2) msq^4),x>100}}];*)


(* ::Subsubsection:: *)
(*Asymmetries*)


(* ::Input:: *)
(*\[CapitalDelta]\[CapitalGamma]tot[m1_,\[Xi]_,msq_,\[Lambda]_,n_,x_]=Piecewise[{{(\[Alpha]s \[Alpha]1 n \[Lambda]^2 \[Xi] m1^7 Kh1[\[Xi]^2] BesselK[1,x])/((432 \[Pi]^2) msq^6 BesselK[2,x]),x<=100},{(\[Alpha]s \[Alpha]1 n \[Lambda]^2 \[Xi] m1^7 Kh1[\[Xi]^2])/((432 \[Pi]^2) msq^6),x>=100}}];(*\[CapitalDelta]\[CapitalGamma]dec*)*)
(*I\[CapitalDelta]\[CapitalSigma]\[Xi][x_?NumericQ,\[Xi]_?NumericQ]:=NIntegrate[((z^2-\[Xi]^2 x^2)^2 (z^2-x^2)^2 BesselK[1,z])/z^2,{z,x,\[Infinity]}]/(x^4 BesselK[2,x]);(*I\[CapitalDelta]\[CapitalSigma]2 or I\[CapitalDelta]\[CapitalSigma]\[Xi]*)*)
(*(*Not in use:*) \[CapitalDelta]\[Sigma]B[m1_,r\[Omega]_,msq_,\[Lambda]_,n_,x_]=Piecewise[{{(n \[Alpha]s \[Alpha]1 \[Lambda]^2 m1^4 r\[Omega] I\[CapitalDelta]\[CapitalSigma]\[Xi][x,r\[Omega]])/(384 msq^6),x<=100},{(n \[Alpha]s \[Alpha]1 \[Lambda]^2 m1^4 r\[Omega] I\[CapitalDelta]\[CapitalSigma]\[Xi][100,r\[Omega]])/(384 msq^6),x>100}}];*)
(*(*Not in use:*) \[CapitalDelta]\[Sigma]G[m1_,\[Xi]_,msq_,\[Lambda]_,n_,x_]=Piecewise[{{(n \[Alpha]s \[Alpha]1 \[Xi]^3 \[Lambda]^2 m1^4 (1-(1/\[Xi])^2)^2 I\[CapitalDelta]\[CapitalSigma]\[Xi][x,\[Xi]])/(384 msq^6),x<=100},{(n \[Alpha]s \[Alpha]1 \[Xi]^3 \[Lambda]^2 m1^4 (1-(1/\[Xi])^2)^2 I\[CapitalDelta]\[CapitalSigma]\[Xi][100,\[Xi]])/(384 msq^6),x>100}}];(*\[CapitalDelta]\[CapitalGamma]ann*)*)


(* ::Input:: *)
(*Idud[x_?NumericQ,\[Xi]_?NumericQ]:=NIntegrate[(z^2-\[Xi]^2 x^2) (8 z^2+\[Xi]^2 x^2)^2 BesselK[1,z],{z,\[Xi] x,\[Infinity]}]/(\[Xi]^4 x^4 BesselK[2,\[Xi] x])*)
(*Iudd[x_?NumericQ,\[Xi]_?NumericQ]:=NIntegrate[(z^2-\[Xi]^2 x^2) (2 z^4-z^2 \[Xi]^2 x^2-\[Xi]^4 x^4) BesselK[1,z],{z,\[Xi] x,\[Infinity]}]/(\[Xi]^4 x^4 BesselK[2,\[Xi] x])*)


(* ::Input:: *)
(*\[Sigma]vuBdd[m1_,\[Xi]_,msq_,\[Lambda]_,q_,x_]=Piecewise[{{(\[Alpha]1 \[Lambda]^2 q^2 m1^2 \[Xi]^2 Iudd[x,\[Xi]])/((64 \[Pi] 6) msq^4),x \[Xi]<=700},{(\[Alpha]1 \[Lambda]^2 q^2 m1^2 \[Xi]^2 Iudd[700/\[Xi],\[Xi]])/((64 \[Pi] 6) msq^4),x \[Xi]>700}}];*)
(*\[Sigma]vdBud[m1_,\[Xi]_,msq_,\[Lambda]_,q_,x_]=Piecewise[{{(\[Alpha]1 \[Lambda]^2 q^2 m1^2 \[Xi]^2 Idud[x,\[Xi]])/((64 \[Pi] 6) msq^4),x \[Xi]<=700},{(\[Alpha]1 \[Lambda]^2 q^2 m1^2 \[Xi]^2 Idud[700/\[Xi],\[Xi]])/((64 \[Pi] 6) msq^4),x \[Xi]>700}}];*)


(* ::Input:: *)
(*\[Epsilon]D[m1_,\[Xi]_,msq_,\[Lambda]_,q_,n_,x_]=\[CapitalDelta]\[CapitalGamma]tot[m1,\[Xi],msq,\[Lambda],n,x]/\[CapitalGamma]BV[\[Lambda],m1,1,msq,n,q,x];*)
(*\[Epsilon]S[m1_,r\[Omega]_,msq_,\[Lambda]_,n_,x_]=\[CapitalDelta]\[Sigma]B[m1,r\[Omega],msq,\[Lambda],n,x]/\[Sigma]vBV[x,m1,1.,msq,\[Lambda],n];*)


(* ::Subsection:: *)
(*Chemical potentials*)


(* ::Input:: *)
(*\[Mu]U[T_,a_]=-10./79.*N\[CapitalDelta]BL[a]/T^2;*)
(*\[Mu]D[T_,a_]=38./79.*N\[CapitalDelta]BL[a]/T^2;*)


(* ::Section:: *)
(*Boltzmann equations*)


(* ::Text:: *)
(*Given the strong interactions, the gluino can be assumed to be in thermal equilibrium during the whole processes of baryon and DM production; consequently only the Boltzmann equation for the Bino abundance has been included in the system. *)


(* ::Input:: *)
(*(*Hubble parameter*)*)
(*H[Tscal_,TT_]:=Sqrt[1/(3 Mpl^2)] Sqrt[mBB XB[a]+1/90 (\[Pi]^2 gR[Log[T[a] Tscal]]) (T[a] Tscal)^4 (a AI[TT])^3+\[CapitalLambda][TT] \[CapitalPhi][a] Mpl]*)


(* ::Input:: *)
(*mBB=1000.;*)
(*mGG=400.;*)
(*\[Lambda]p=0.03;*)
(*m1d=10^6;*)
(*mup=10^8;*)


(* ::Input:: *)
(*TR=50.;*)


(* ::Input:: *)
(*Clear[trialS1]*)


(* ::Input:: *)
(*(*CORRECTED*)*)
(*trialS1=NDSolve[{Derivative[1][\[CapitalPhi]][a]==-((\[CapitalGamma]\[Phi][TR] Sqrt[a] AI[TT]^(3/2) \[CapitalPhi][a])/H[Tscal,TT]),Derivative[1][XB][a]==-1/H[Tscal,TT] \[CapitalGamma]BV[\[Lambda]p,mBB,1,m1d,18,1/3,mBB/(T[a] Tscal)] Sqrt[a] AI[TT]^(3/2) (XB[a]-Neq[T[a] Tscal,mBB] (a AI[TT])^3)(*B->udd*)*)
(*-1/H[Tscal,TT] \[Sigma]vBV[mBB/(T[a] Tscal),mBB,1,m1d,\[Lambda]p,18] a^(-5/2) AI[TT]^(-3/2) NSMeq[T[a] Tscal] (a AI[TT])^3 (XB[a]-Neq[T[a] Tscal,mBB] (a AI[TT])^3)(*Bu->dd + Bb->ud*)*)
(*-1/H[Tscal,TT] \[CapitalGamma]bbg[mBB,mGG,m1d,3,1/3,mBB/(T[a] Tscal)] Sqrt[a] AI[TT]^(3/2) (XB[a]-Neq[T[a] Tscal,mBB] (a AI[TT])^3)(*B->Gff*)*)
(*-(*Is this already defined as the sum of cross sections?*)((a^(-5/2)) (AI[TT]^(-3/2)) )/H[Tscal,TT] \[Sigma]vBGq[mBB/(T[a] Tscal),mBB,mGG,m1d](*(NSMeq[T[a] Tscal] (a AI[TT])^3)*) Neq[T[a] Tscal,mGG](a AI[TT])^3 (XB[a]-Neq[T[a] Tscal,mBB] (a AI[TT])^3)(*Bq->Gq*)*)
(*-(a^(-5/2) AI[TT]^(-3/2))/H[Tscal,TT] \[Sigma]vBq[mBB/(T[a] Tscal),mBB,mGG,m1d]  Neq[T[a] Tscal,mGG] (a AI[TT])^3 (XB[a] - Neq[T[a] Tscal,mBB] (a AI[TT])^3)(*BG->qq*)*)
(*-1/H[Tscal,TT] 2 (*why 2?*)(\[Sigma]vBff[mBB/(T[a] Tscal),mBB,m1d](*BB->ff*)+\[Sigma]vHH[mBB/(T[a] Tscal),mup](*BB->HH*)) a^(-5/2) AI[TT]^(-3/2) (XB[a]^2-Neq[T[a] Tscal,mBB]^2 (a AI[TT])^6)*)
(*+(\[CapitalGamma]\[Phi][TR] Sqrt[a] AI[TT]^(3/2) \[CapitalPhi][a])/H[Tscal,TT] \[CapitalLambda][TT] BxB/mBB/.BxB->1,*)
(*Derivative[1][T][a]==1/(1+((T[a] Tscal) dgR[T[a] Tscal])/(4 gR[Log[T[a] Tscal]])) (-((gS[Log[T[a] Tscal]] T[a])/(gR[Log[T[a] Tscal]] a))+(gS[Log[T[a] Tscal]]/(3/45 gR[Log[T[a] Tscal]] 2 \[Pi]^2 gS[Log[T[a] Tscal]] (T[a] Tscal)^3 )) ( a^(-5/2) AI[TT]^(-3/2))/H[Tscal,TT] (\[CapitalGamma]\[Phi][TR] \[CapitalLambda][TT] \[CapitalPhi][a] Mpl)/Tscal)*)
(*(*-(T[a]/a)+(\[CapitalGamma]\[Phi][TR] \[CapitalLambda][TT] a^(-5/2) AI[TT]^(-3/2) \[CapitalPhi][a] Mpl)/(3/45 ((2 \[Pi]^2) gS[Log[T[a] Tscal]] (T[a] Tscal)^3 (H[Tscal,TT])) Tscal)*),Derivative[1][N\[CapitalDelta]BL][a]==1/H[Tscal,TT] \[Epsilon]D[mBB,mGG/mBB,m1d,\[Lambda]p,1/3,18,mBB/(T[a] Tscal)] \[CapitalGamma]BV[\[Lambda]p,mBB,1,m1d,18,1,mBB/(T[a] Tscal)] (*why not just using \[CapitalDelta]\[CapitalGamma]tot?*)Sqrt[a] AI[TT]^(3/2) (XB[a]-Neq[T[a] Tscal,mBB] (a AI[TT])^3)*)
(*+(NSMeq[T[a] Tscal] (a AI[TT])^3 (XB[a]-Neq[T[a] Tscal,mBB] (a AI[TT])^3) \[Epsilon]S[mBB,mGG/mBB,m1d,\[Lambda]p,18,mBB/(T[a] Tscal)] \[Sigma]vBV[mBB/(T[a] Tscal),mBB,mGG/mBB,m1d,\[Lambda]p,18](*why not just using \[CapitalDelta]\[Sigma]v?*) a^(-5/2) AI[TT]^(-3/2))/(H[Tscal,TT])*)
(*-(3 Neq[T[a] Tscal,mBB](a AI[TT])^3 \[CapitalGamma]BV[\[Lambda]p,mBB,1,m1d,2,1/3(*why?*),mBB/(T[a] Tscal)] Sqrt[a] AI[TT]^(3/2) (\[Mu]U[T[a] Tscal,a]+2 \[Mu]D[T[a] Tscal,a]))/(H[Tscal,TT] (T[a] Tscal))*)
(*-(4 \[Alpha]s Neq[T[a] Tscal,mGG](a AI[TT])^3 \[CapitalGamma]BV[\[Lambda]p,mBB,mGG/mBB,m1d,2,1,mBB/(T[a] Tscal)] Sqrt[a] AI[TT]^(3/2) (\[Mu]U[T[a] Tscal,a]+2 \[Mu]D[T[a] Tscal,a]))/(\[Alpha]1 H[Tscal,TT] (T[a] Tscal))(*different factors than overleaf*)*)
(*-1/((T[a] Tscal) H[Tscal,TT]) 6 NSMeq[T[a] Tscal] \[Sigma]vuBdd[mBB,1,m1d,\[Lambda]p,1/3,mBB/(T[a] Tscal)] (\[Mu]U[T[a] Tscal,a] XB[a]+2 \[Mu]D[T[a] Tscal,a] Neq[T[a] Tscal,mBB] (a AI[TT])^3) a^(-5/2) AI[TT]^(-3/2)*)
(*-1/(\[Alpha]1 H[Tscal,TT] (T[a] Tscal)) 8 \[Alpha]s NSMeq[T[a] Tscal] \[Sigma]vuBdd[mBB,mGG/mBB,m1d,\[Lambda]p,1,mBB/(T[a] Tscal)] a^(-5/2) AI[TT]^(-3/2) (\[Mu]U[T[a] Tscal,a] Neq[T[a] Tscal,mGG] (a AI[TT])^3+2 \[Mu]D[T[a] Tscal,a] Neq[T[a] Tscal,mGG] (a AI[TT])^3)(*different factors than overleaf*)*)
(*-1/((T[a] Tscal) H[Tscal,TT]) 12 NSMeq[T[a] Tscal] \[Sigma]vdBud[mBB,1,m1d,\[Lambda]p,1/3,mBB/(T[a] Tscal)] (\[Mu]D[T[a] Tscal,a] XB[a]+(\[Mu]U[T[a] Tscal,a]+2 \[Mu]D[T[a] Tscal,a]) Neq[T[a] Tscal,mBB] (a AI[TT])^3) a^(-5/2) AI[TT]^(-3/2)*)
(*-1/(\[Alpha]1 H[Tscal,TT] (T[a] Tscal)) 16 \[Alpha]s NSMeq[T[a] Tscal] \[Sigma]vdBud[mBB,mGG/mBB,m1d,\[Lambda]p,1,mBB/(T[a] Tscal)] a^(-5/2) AI[TT]^(-3/2) (\[Mu]D[T[a] Tscal,a] Neq[T[a] Tscal,mGG] (a AI[TT])^3+(\[Mu]U[T[a] Tscal,a]+2 \[Mu]D[T[a] Tscal,a]) Neq[T[a] Tscal,mGG] (a AI[TT])^3)(*different factors than overleaf*),\[CapitalPhi][1]==(10 \[Rho]R[10^6] AI[TT]^3)/(Mpl \[CapitalLambda][TT]),XB[1]==0.0,T[1]==10^6/Tscal,N\[CapitalDelta]BL[1]==0.0},{\[CapitalPhi],XB,T,N\[CapitalDelta]BL},{a,1,4*10^6},MaxSteps->\[Infinity],MaxStepSize->10^5]*)


(* ::Input:: *)
(*LogLogPlot[{XB[x]/.trialS1,N\[CapitalDelta]BL[x]*10^10/.trialS1,(\[CapitalPhi][x]*Mpl)/.trialS1},{x,1,10^7},PlotStyle->{Red,{Dashed,Magenta},{DotDashed,Purple}},PlotRange->{{1,10^7},{10^-8,10^6}}]*)


(* ::Input:: *)
(*(*old trialS1=NDSolve[{(\[CapitalPhi]^\[Prime])[a]\[Equal]-((\[CapitalGamma]\[Phi][TR] Sqrt[a] AI[TT]^(3/2) \[CapitalPhi][a])/H[Tscal,TT]),(XB^\[Prime])[a]\[Equal]-(1/H[Tscal,TT])\[CapitalGamma]BV[\[Lambda]p,mBB,1,m1d,18,1/3,mBB/(T[a] Tscal)] Sqrt[a] AI[TT]^(3/2) (XB[a]-Neq[T[a] Tscal,mBB] (a AI[TT])^3)(*B->udd*)*)
(*-1/H[Tscal,TT]\[Sigma]vBV[mBB/(T[a] Tscal),mBB,1,m1d,\[Lambda]p,18] a^(-5/2) AI[TT]^(-3/2) NSMeq[T[a] Tscal] (a AI[TT])^3 (XB[a]-Neq[T[a] Tscal,mBB] (a AI[TT])^3)(*Bu->dd + Bb->ud*)*)
(*-1/H[Tscal,TT]\[CapitalGamma]bbg[mBB,mGG,m1d,3,1/3,mBB/(T[a] Tscal)] Sqrt[a] AI[TT]^(3/2) (XB[a]-Neq[T[a] Tscal,mBB] (a AI[TT])^3)(*B->Gff*)*)
(*-1/H[Tscal,TT]\[Sigma]vBGq[mBB/(T[a] Tscal),mBB,mGG,m1d] a^(-5/2) AI[TT]^(-3/2) (NSMeq[T[a] Tscal] (a AI[TT])^3) (XB[a]-Neq[T[a] Tscal,mBB] (a AI[TT])^3)*)
(*-1/H[Tscal,TT]\[Sigma]vBq[mBB/(T[a] Tscal),mBB,mGG,m1d] a^(-5/2) AI[TT]^(-3/2) (XB[a] Neq[T[a] Tscal,mGG] (a AI[TT])^3-Neq[T[a] Tscal,mGG] Neq[T[a] Tscal,mBB] (a AI[TT])^6)*)
(*-1/H[Tscal,TT]2 (\[Sigma]vBff[mBB/(T[a] Tscal),mBB,m1d]+\[Sigma]vHH[mBB/(T[a] Tscal),mup]) a^(-5/2) AI[TT]^(-3/2) (XB[a]^2-Neq[T[a] Tscal,mBB]^2 (a AI[TT])^6),(T^\[Prime])[a]\[Equal]-(T[a]/a)+(\[CapitalGamma]\[Phi][TR] \[CapitalLambda][TT] a^(-5/2) AI[TT]^(-3/2) \[CapitalPhi][a] Mpl)/(3/45 ((2 \[Pi]^2) gS[Log[T[a] Tscal]] (T[a] Tscal)^3 (H[Tscal,TT])) Tscal),(N\[CapitalDelta]BL^\[Prime])[a]\[Equal]1/H[Tscal,TT]\[Epsilon]D[mBB,mGG/mBB,m1d,\[Lambda]p,1/3,18,mBB/(T[a] Tscal)] \[CapitalGamma]BV[\[Lambda]p,mBB,1,m1d,18,1,mBB/(T[a] Tscal)] Sqrt[a] AI[TT]^(3/2) (XB[a]-Neq[T[a] Tscal,mBB] (a AI[TT])^3)+(NSMeq[T[a] Tscal] (a AI[TT])^3 (XB[a]-Neq[T[a] Tscal,mBB] (a AI[TT])^3) \[Epsilon]S[mBB,mGG/mBB,m1d,\[Lambda]p,18,mBB/(T[a] Tscal)] \[Sigma]vBV[mBB/(T[a] Tscal),mBB,mGG/mBB,m1d,\[Lambda]p,18] a^(-5/2) AI[TT]^(-3/2))/(H[Tscal,TT])-(3 Neq[T[a] Tscal,mBB] \[CapitalGamma]BV[\[Lambda]p,mBB,1,m1d,2,1/3,mBB/(T[a] Tscal)] Sqrt[a] AI[TT]^(3/2) (\[Mu]U[T[a] Tscal,a]+2 \[Mu]D[T[a] Tscal,a]))/((H[Tscal,TT]) (T[a] Tscal))-(4 \[Alpha]s Neq[T[a] Tscal,mGG] \[CapitalGamma]BV[\[Lambda]p,mBB,mGG/mBB,m1d,2,1,mBB/(T[a] Tscal)] Sqrt[a] AI[TT]^(3/2) (\[Mu]U[T[a] Tscal,a]+2 \[Mu]D[T[a] Tscal,a]))/(\[Alpha]1 (H[Tscal,TT]) (T[a] Tscal))-(6 NSMeq[T[a] Tscal] \[Sigma]vuBdd[mBB,1,m1d,\[Lambda]p,1/3,mBB/(T[a] Tscal)] (\[Mu]U[T[a] Tscal,a] XB[a]+2 \[Mu]D[T[a] Tscal,a] Neq[T[a] Tscal,mBB] (a AI[TT])^3) a^(-5/2) AI[TT]^(-3/2))/((T[a] Tscal) (H[Tscal,TT]))-(8 \[Alpha]s NSMeq[T[a] Tscal] \[Sigma]vuBdd[mBB,mGG/mBB,m1d,\[Lambda]p,1,mBB/(T[a] Tscal)] a^(-5/2) AI[TT]^(-3/2) (\[Mu]U[T[a] Tscal,a] Neq[T[a] Tscal,mGG] (a AI[TT])^3+2 \[Mu]D[T[a] Tscal,a] Neq[T[a] Tscal,mGG] (a AI[TT])^3))/(\[Alpha]1 (H[Tscal,TT]) (T[a] Tscal))-(12 NSMeq[T[a] Tscal] \[Sigma]vdBud[mBB,1,m1d,\[Lambda]p,1/3,mBB/(T[a] Tscal)] (\[Mu]D[T[a] Tscal,a] XB[a]+(\[Mu]U[T[a] Tscal,a]+2 \[Mu]D[T[a] Tscal,a]) Neq[T[a] Tscal,mBB] (a AI[TT])^3) a^(-5/2) AI[TT]^(-3/2))/((T[a] Tscal) (H[Tscal,TT]))-(16 \[Alpha]s NSMeq[T[a] Tscal] \[Sigma]vdBud[mBB,mGG/mBB,m1d,\[Lambda]p,1,mBB/(T[a] Tscal)] a^(-5/2) AI[TT]^(-3/2) (\[Mu]D[T[a] Tscal,a] Neq[T[a] Tscal,mGG] (a AI[TT])^3+(\[Mu]U[T[a] Tscal,a]+2 \[Mu]D[T[a] Tscal,a]) Neq[T[a] Tscal,mGG] (a AI[TT])^3))/(\[Alpha]1 (H[Tscal,TT]) (T[a] Tscal)),\[CapitalPhi][1]\[Equal](10 \[Rho]R[10^6] AI[TT]^3)/(Mpl \[CapitalLambda][TT]),XB[1]\[Equal]0.0,T[1]\[Equal]10^6/Tscal,N\[CapitalDelta]BL[1]\[Equal]0.0},{\[CapitalPhi],XB,T,N\[CapitalDelta]BL},{a,1,10^7},MaxSteps\[Rule]\[Infinity],MaxStepSize\[Rule]10^5]*)*)


(* ::Input:: *)
(*\[Sigma]vdBud[mBB,mGG/mBB,m1d,\[Lambda]p,1,mBB/10^6]*)


(* ::Input:: *)
(*\[Sigma]vdBud[mBB,1,m1d,\[Lambda]p,1/3,mBB/10^6]*)


(* ::Input:: *)
(*\[Sigma]vuBdd[mBB,mGG/mBB,m1d,\[Lambda]p,1,mBB/10^6]*)


(* ::Input:: *)
(*pS1=LogLogPlot[{XB[x]/.trialS1,N\[CapitalDelta]BL[x]*10^10/.trialS1,(\[CapitalPhi][x]*Mpl)/.trialS1},{x,1,10^7},PlotStyle->{Red,{Dashed,Magenta},{DotDashed,Purple}},PlotRange->{{1,10^7},{10^-8,10^6}}]*)


(* ::Input:: *)
(*pS1t=LogLogPlot[{Tscal*T[x]/.trialS1},{x,1,10^7},PlotStyle->{Red}]*)


(* ::Input:: *)
(*mBB=1000.;*)
(*mGG=400.;*)
(*\[Lambda]p=0.03;*)
(*m1d=10^7;*)
(*mup=10^7;*)


(* ::Input:: *)
(*TR=5.;*)


(* ::Input:: *)
(*Clear[trialS2]*)


(* ::Input:: *)
(*trialS2=NDSolve[{Derivative[1][\[CapitalPhi]][a]==-\[CapitalGamma]\[Phi][TR]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(1/2)*AI[TT]^(3/2)*\[CapitalPhi][a],Derivative[1][XB][a]== -\[CapitalGamma]BV[\[Lambda]p,mBB,1,m1d,18,1/3,mBB/(T[a]*Tscal)](Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(1/2)*AI[TT]^(3/2)*(XB[a]-Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)-\[Sigma]vBV[mBB/(T[a]*Tscal),mBB,1,m1d,\[Lambda]p,18]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)*NSMeq[T[a]*Tscal]*(a*AI[TT])^3*(XB[a]-Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)-\[CapitalGamma]bbg[mBB,mGG,m1d,3,1/3,mBB/(T[a]*Tscal)]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(1/2)*AI[TT]^(3/2)*(XB[a]-Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)-\[Sigma]vBGq[mBB/(T[a]*Tscal),mBB,mGG,m1d]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)*(NSMeq[T[a]*Tscal]*(a*AI[TT])^3)*(XB[a]-Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)-\[Sigma]vBq[mBB/(T[a]*Tscal),mBB,mGG,m1d]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)*(XB[a]*Neq[T[a]*Tscal,mGG]*(a*AI[TT])^3-Neq[T[a]*Tscal,mGG]*Neq[T[a]*Tscal,mBB]*(a*AI[TT])^6)-2*(\[Sigma]vBff[mBB/(T[a]*Tscal),mBB,m1d]+\[Sigma]vHH[mBB/(T[a]*Tscal),mup])/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)*(XB[a]^2-Neq[T[a]*Tscal,mBB]^2*(a*AI[TT])^6),Derivative[1][T][a]== (-T[a]/(a)+1/3*\[CapitalGamma]\[Phi][TR]*\[CapitalLambda][TT]*1/((2*Pi^2/45)*gS[Log[T[a]*Tscal]]*(T[a]*Tscal)^3*(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)]))*a^(-5/2)*AI[TT]^(-3/2)*\[CapitalPhi][a]*Mpl/Tscal),Derivative[1][N\[CapitalDelta]BL][a]== \[Epsilon]D[mBB,mGG/mBB,m1d,\[Lambda]p,1/3,18,mBB/(T[a]*Tscal)]*\[CapitalGamma]BV[\[Lambda]p,mBB,1,m1d,18,1,mBB/(T[a]*Tscal)]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(1/2)*AI[TT]^(3/2)*(XB[a]-Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)+NSMeq[T[a]*Tscal]*(a*AI[TT])^3*(XB[a]-Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)*\[Epsilon]S[mBB,mGG/mBB,m1d,\[Lambda]p,18,mBB/(T[a]*Tscal)]*\[Sigma]vBV[mBB/(T[a]*Tscal),mBB,mGG/mBB,m1d,\[Lambda]p,18]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)-3*Neq[T[a]*Tscal,mBB]*\[CapitalGamma]BV[\[Lambda]p,mBB,1,m1d,2,1/3,mBB/(T[a]*Tscal)]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(1/2)*AI[TT]^(3/2)*(\[Mu]U[T[a]*Tscal,a]+2*\[Mu]D[T[a]*Tscal,a])*1/(T[a]*Tscal)-4*\[Alpha]s/\[Alpha]1*Neq[T[a]*Tscal,mGG]*\[CapitalGamma]BV[\[Lambda]p,mBB,mGG/mBB,m1d,2,1,mBB/(T[a]*Tscal)]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(1/2)*AI[TT]^(3/2)*(\[Mu]U[T[a]*Tscal,a]+2*\[Mu]D[T[a]*Tscal,a])*1/(T[a]*Tscal)-6*NSMeq[T[a]*Tscal]*\[Sigma]vuBdd[mBB,1,m1d,\[Lambda]p,1/3,mBB/(T[a]*Tscal)]*(\[Mu]U[T[a]*Tscal,a]*XB[a]+2*\[Mu]D[T[a]*Tscal,a]*Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)*1/(T[a]*Tscal)/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)-8*\[Alpha]s/\[Alpha]1*NSMeq[T[a]*Tscal]*\[Sigma]vuBdd[mBB,mGG/mBB,m1d,\[Lambda]p,1,mBB/(T[a]*Tscal)]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)*(\[Mu]U[T[a]*Tscal,a]*Neq[T[a]*Tscal,mGG]*(a*AI[TT])^3+2*\[Mu]D[T[a]*Tscal,a]*Neq[T[a]*Tscal,mGG]*(a*AI[TT])^3)*1/(T[a]*Tscal)-12*NSMeq[T[a]*Tscal]*\[Sigma]vdBud[mBB,1,m1d,\[Lambda]p,1/3,mBB/(T[a]*Tscal)]*(\[Mu]D[T[a]*Tscal,a]*XB[a]+(\[Mu]U[T[a]*Tscal,a]+2*\[Mu]D[T[a]*Tscal,a])*Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)*1/(T[a]*Tscal)/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)-16*\[Alpha]s/\[Alpha]1*NSMeq[T[a]*Tscal]*\[Sigma]vdBud[mBB,mGG/mBB,m1d,\[Lambda]p,1,mBB/(T[a]*Tscal)]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)*(\[Mu]D[T[a]*Tscal,a]*Neq[T[a]*Tscal,mGG]*(a*AI[TT])^3+(\[Mu]U[T[a]*Tscal,a]+2*\[Mu]D[T[a]*Tscal,a])*Neq[T[a]*Tscal,mGG]*(a*AI[TT])^3)*1/(T[a]*Tscal),\[CapitalPhi][1]== 10*\[Rho]R[10^6]/Mpl*(AI[TT])^3/\[CapitalLambda][TT],XB[1]== 0.0,T[1]== 10^6/Tscal,N\[CapitalDelta]BL[1]== 0.0},{\[CapitalPhi],XB,T,N\[CapitalDelta]BL},{a,1,10^9},MaxSteps->\[Infinity],MaxStepSize->10^6] *)


(* ::Input:: *)
(*pS2=LogLogPlot[{XB[x]/.trialS2,N\[CapitalDelta]BL[x]*10^10/.trialS2,(\[CapitalPhi][x]*Mpl)/.trialS2},{x,1,10^9},PlotStyle->{Red,{Dashed,Magenta},{DotDashed,Purple}},PlotRange->{{1,10^9},{10^-8,10^6}}]*)


(* ::Input:: *)
(*pS2t=LogLogPlot[{Tscal*T[x]/.trialS2},{x,1,10^7},PlotStyle->{Red}]*)


(* ::Input:: *)
(*mBB=1000.;*)
(*mGG=400.;*)
(*\[Lambda]p=0.03;*)
(*m1d=10^7;*)
(*mup=10^7;*)


(* ::Input:: *)
(*Clear[trialS3]*)


(* ::Input:: *)
(*trialS3=NDSolve[{Derivative[1][\[CapitalPhi]][a]==-\[CapitalGamma]\[Phi][TR]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(1/2)*AI[TT]^(3/2)*\[CapitalPhi][a],Derivative[1][XB][a]== -\[CapitalGamma]BV[\[Lambda]p,mBB,1,m1d,18,1/3,mBB/(T[a]*Tscal)](Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(1/2)*AI[TT]^(3/2)*(XB[a]-Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)-\[Sigma]vBV[mBB/(T[a]*Tscal),mBB,1,m1d,\[Lambda]p,18]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)*NSMeq[T[a]*Tscal]*(a*AI[TT])^3*(XB[a]-Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)-\[CapitalGamma]bbg[mBB,mGG,m1d,3,1/3,mBB/(T[a]*Tscal)]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(1/2)*AI[TT]^(3/2)*(XB[a]-Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)-\[Sigma]vBGq[mBB/(T[a]*Tscal),mBB,mGG,m1d]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)*(NSMeq[T[a]*Tscal]*(a*AI[TT])^3)*(XB[a]-Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)-\[Sigma]vBq[mBB/(T[a]*Tscal),mBB,mGG,m1d]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)*(XB[a]*Neq[T[a]*Tscal,mGG]*(a*AI[TT])^3-Neq[T[a]*Tscal,mGG]*Neq[T[a]*Tscal,mBB]*(a*AI[TT])^6)-2*(\[Sigma]vBff[mBB/(T[a]*Tscal),mBB,m1d]+\[Sigma]vHH[mBB/(T[a]*Tscal),mup])/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)*(XB[a]^2-Neq[T[a]*Tscal,mBB]^2*(a*AI[TT])^6)+\[CapitalLambda][TT]*a^(1/2)*AI[TT]^(3/2)*BxB/m\[Phi]*\[CapitalGamma]\[Phi][TR]*\[CapitalPhi][a]*Mpl/(Sqrt[1/(3*Mpl^2)]*Sqrt[XB[a]*mBB+((Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)]),Derivative[1][T][a]== (-T[a]/(a)+1/3*\[CapitalGamma]\[Phi][TR]*\[CapitalLambda][TT]*1/((2*Pi^2/45)*gS[Log[T[a]*Tscal]]*(T[a]*Tscal)^3*(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)]))*a^(-5/2)*AI[TT]^(-3/2)*\[CapitalPhi][a]*Mpl/Tscal),Derivative[1][N\[CapitalDelta]BL][a]== \[Epsilon]D[mBB,mGG/mBB,m1d,\[Lambda]p,1/3,18,mBB/(T[a]*Tscal)]*\[CapitalGamma]BV[\[Lambda]p,mBB,1,m1d,18,1,mBB/(T[a]*Tscal)]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(1/2)*AI[TT]^(3/2)*(XB[a]-Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)+NSMeq[T[a]*Tscal]*(a*AI[TT])^3*(XB[a]-Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)*\[Epsilon]S[mBB,mGG/mBB,m1d,\[Lambda]p,18,mBB/(T[a]*Tscal)]*\[Sigma]vBV[mBB/(T[a]*Tscal),mBB,mGG/mBB,m1d,\[Lambda]p,18]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)-3*Neq[T[a]*Tscal,mBB]*\[CapitalGamma]BV[\[Lambda]p,mBB,1,m1d,2,1/3,mBB/(T[a]*Tscal)]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(1/2)*AI[TT]^(3/2)*(\[Mu]U[T[a]*Tscal,a]+2*\[Mu]D[T[a]*Tscal,a])*1/(T[a]*Tscal)-4*\[Alpha]s/\[Alpha]1*Neq[T[a]*Tscal,mGG]*\[CapitalGamma]BV[\[Lambda]p,mBB,mGG/mBB,m1d,2,1,mBB/(T[a]*Tscal)]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(1/2)*AI[TT]^(3/2)*(\[Mu]U[T[a]*Tscal,a]+2*\[Mu]D[T[a]*Tscal,a])*1/(T[a]*Tscal)-6*NSMeq[T[a]*Tscal]*\[Sigma]vuBdd[mBB,1,m1d,\[Lambda]p,1/3,mBB/(T[a]*Tscal)]*(\[Mu]U[T[a]*Tscal,a]*XB[a]+2*\[Mu]D[T[a]*Tscal,a]*Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)*1/(T[a]*Tscal)/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)-8*\[Alpha]s/\[Alpha]1*NSMeq[T[a]*Tscal]*\[Sigma]vuBdd[mBB,mGG/mBB,m1d,\[Lambda]p,1,mBB/(T[a]*Tscal)]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)*(\[Mu]U[T[a]*Tscal,a]*Neq[T[a]*Tscal,mGG]*(a*AI[TT])^3+2*\[Mu]D[T[a]*Tscal,a]*Neq[T[a]*Tscal,mGG]*(a*AI[TT])^3)*1/(T[a]*Tscal)-12*NSMeq[T[a]*Tscal]*\[Sigma]vdBud[mBB,1,m1d,\[Lambda]p,1/3,mBB/(T[a]*Tscal)]*(\[Mu]D[T[a]*Tscal,a]*XB[a]+(\[Mu]U[T[a]*Tscal,a]+2*\[Mu]D[T[a]*Tscal,a])*Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)*1/(T[a]*Tscal)/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)-16*\[Alpha]s/\[Alpha]1*NSMeq[T[a]*Tscal]*\[Sigma]vdBud[mBB,mGG/mBB,m1d,\[Lambda]p,1,mBB/(T[a]*Tscal)]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)*(\[Mu]D[T[a]*Tscal,a]*Neq[T[a]*Tscal,mGG]*(a*AI[TT])^3+(\[Mu]U[T[a]*Tscal,a]+2*\[Mu]D[T[a]*Tscal,a])*Neq[T[a]*Tscal,mGG]*(a*AI[TT])^3)*1/(T[a]*Tscal),\[CapitalPhi][1]== 10*\[Rho]R[10^6]/Mpl*(AI[TT])^3/\[CapitalLambda][TT],XB[1]== 0.0,T[1]== 10^6/Tscal,N\[CapitalDelta]BL[1]== 0.0},{\[CapitalPhi],XB,T,N\[CapitalDelta]BL},{a,1,10^9},MaxSteps->\[Infinity],MaxStepSize->10^6] *)


(* ::Input:: *)
(*pS3=LogLogPlot[{XB[x]/.trialS3,N\[CapitalDelta]BL[x]*10^10/.trialS3,(\[CapitalPhi][x]*Mpl)/.trialS3},{x,1,10^9},PlotStyle->{Red,{Dashed,Magenta},{DotDashed,Purple}},PlotRange->{{1,10^9},{10^-8,10^6}}]*)


(* ::Input:: *)
(*pS3t=LogLogPlot[{Tscal*T[x]/.trialS3},{x,1,10^7},PlotStyle->{Red}]*)


(* ::Input:: *)
(*mBB=10000.;*)
(*mGG=3000.;*)
(*\[Lambda]p=0.3;*)
(*m1d=10^7;*)
(*mup=10^7;*)
(*BxB=1.;*)
(*TT=10^6;*)
(*TR=50;*)
(*Tscal=10^6;*)
(*m\[Phi]=10^5;*)


(* ::Input:: *)
(*Clear[trialS4]*)


(* ::Input:: *)
(*trialS4=NDSolve[{Derivative[1][\[CapitalPhi]][a]==-\[CapitalGamma]\[Phi][TR]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(1/2)*AI[TT]^(3/2)*\[CapitalPhi][a],Derivative[1][XB][a]== -\[CapitalGamma]BV[\[Lambda]p,mBB,1,m1d,18,1/3,mBB/(T[a]*Tscal)](Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(1/2)*AI[TT]^(3/2)*(XB[a]-Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)-\[Sigma]vBV[mBB/(T[a]*Tscal),mBB,1,m1d,\[Lambda]p,18]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)*NSMeq[T[a]*Tscal]*(a*AI[TT])^3*(XB[a]-Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)-\[CapitalGamma]bbg[mBB,mGG,m1d,3,1/3,mBB/(T[a]*Tscal)]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(1/2)*AI[TT]^(3/2)*(XB[a]-Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)-\[Sigma]vBGq[mBB/(T[a]*Tscal),mBB,mGG,m1d]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)*(NSMeq[T[a]*Tscal]*(a*AI[TT])^3)*(XB[a]-Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)-\[Sigma]vBq[mBB/(T[a]*Tscal),mBB,mGG,m1d]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)*(XB[a]*Neq[T[a]*Tscal,mGG]*(a*AI[TT])^3-Neq[T[a]*Tscal,mGG]*Neq[T[a]*Tscal,mBB]*(a*AI[TT])^6)-2*(\[Sigma]vBff[mBB/(T[a]*Tscal),mBB,m1d]+\[Sigma]vHH[mBB/(T[a]*Tscal),mup])/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)*(XB[a]^2-Neq[T[a]*Tscal,mBB]^2*(a*AI[TT])^6)+BxB/m\[Phi]*a^(0.5)*AI[TT]^(1.5)*\[CapitalGamma]\[Phi][TR]*\[CapitalPhi][a]*Mpl*\[CapitalLambda][TT]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)]),Derivative[1][T][a]== (-T[a]/(a)+1/3*(1-BxB*mBB/m\[Phi])*\[CapitalGamma]\[Phi][TR]*\[CapitalLambda][TT]*1/((2*Pi^2/45)*gS[Log[T[a]*Tscal]]*(T[a]*Tscal)^3*(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)]))*a^(-5/2)*AI[TT]^(-3/2)*\[CapitalPhi][a]*Mpl/Tscal),Derivative[1][N\[CapitalDelta]BL][a]== \[Epsilon]D[mBB,mGG/mBB,m1d,\[Lambda]p,1/3,18,mBB/(T[a]*Tscal)]*\[CapitalGamma]BV[\[Lambda]p,mBB,1,m1d,18,1,mBB/(T[a]*Tscal)]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(1/2)*AI[TT]^(3/2)*(XB[a]-Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)+NSMeq[T[a]*Tscal]*(a*AI[TT])^3*(XB[a]-Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)*\[Epsilon]S[mBB,mGG/mBB,m1d,\[Lambda]p,18,mBB/(T[a]*Tscal)]*\[Sigma]vBV[mBB/(T[a]*Tscal),mBB,mGG/mBB,m1d,\[Lambda]p,18]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)-3*Neq[T[a]*Tscal,mBB]*\[CapitalGamma]BV[\[Lambda]p,mBB,1,m1d,2,1/3,mBB/(T[a]*Tscal)]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(1/2)*AI[TT]^(3/2)*(\[Mu]U[T[a]*Tscal,a]+2*\[Mu]D[T[a]*Tscal,a])*1/(T[a]*Tscal)-4*\[Alpha]s/\[Alpha]1*Neq[T[a]*Tscal,mGG]*\[CapitalGamma]BV[\[Lambda]p,mBB,mGG/mBB,m1d,2,1,mBB/(T[a]*Tscal)]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(1/2)*AI[TT]^(3/2)*(\[Mu]U[T[a]*Tscal,a]+2*\[Mu]D[T[a]*Tscal,a])*1/(T[a]*Tscal)-6*NSMeq[T[a]*Tscal]*\[Sigma]vuBdd[mBB,1,m1d,\[Lambda]p,1/3,mBB/(T[a]*Tscal)]*(\[Mu]U[T[a]*Tscal,a]*XB[a]+2*\[Mu]D[T[a]*Tscal,a]*Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)*1/(T[a]*Tscal)/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)-8*\[Alpha]s/\[Alpha]1*NSMeq[T[a]*Tscal]*\[Sigma]vuBdd[mBB,mGG/mBB,m1d,\[Lambda]p,1,mBB/(T[a]*Tscal)]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)*(\[Mu]U[T[a]*Tscal,a]*Neq[T[a]*Tscal,mGG]*(a*AI[TT])^3+2*\[Mu]D[T[a]*Tscal,a]*Neq[T[a]*Tscal,mGG]*(a*AI[TT])^3)*1/(T[a]*Tscal)-12*NSMeq[T[a]*Tscal]*\[Sigma]vdBud[mBB,1,m1d,\[Lambda]p,1/3,mBB/(T[a]*Tscal)]*(\[Mu]D[T[a]*Tscal,a]*XB[a]+(\[Mu]U[T[a]*Tscal,a]+2*\[Mu]D[T[a]*Tscal,a])*Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)*1/(T[a]*Tscal)/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)-16*\[Alpha]s/\[Alpha]1*NSMeq[T[a]*Tscal]*\[Sigma]vdBud[mBB,mGG/mBB,m1d,\[Lambda]p,1,mBB/(T[a]*Tscal)]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)*(\[Mu]D[T[a]*Tscal,a]*Neq[T[a]*Tscal,mGG]*(a*AI[TT])^3+(\[Mu]U[T[a]*Tscal,a]+2*\[Mu]D[T[a]*Tscal,a])*Neq[T[a]*Tscal,mGG]*(a*AI[TT])^3)*1/(T[a]*Tscal),\[CapitalPhi][1]== 10*\[Rho]R[10^6]/Mpl*(AI[TT])^3/\[CapitalLambda][TT],XB[1]== 0.0,T[1]== 10^6/Tscal,N\[CapitalDelta]BL[1]== 0.0},{\[CapitalPhi],XB,T,N\[CapitalDelta]BL},{a,1,10^7},MaxSteps->\[Infinity],MaxStepSize->10^6] *)


(* ::Input:: *)
(*pS4=LogLogPlot[{XB[x]/.trialS4,N\[CapitalDelta]BL[x]/.trialS4,(\[CapitalPhi][x]*Mpl)/.trialS4},{x,1,10^7},PlotStyle->{Red,{Dashed,Magenta},{DotDashed,Purple}},PlotRange->{{1,10^7},{10^-8,10^6}}]*)


(* ::Input:: *)
(*text1=Graphics[{Purple,Text[Style["\!\(\*SubscriptBox[\(\[Xi]\), \(\[CapitalPhi]\)]\)",14],{Log[20],Log[10^3]}]}];*)
(*text2=Graphics[{Red,Text[Style["\!\(\*SubscriptBox[\(N\), OverscriptBox[\(B\), \(~\)]]\)",14],{Log[100],Log[1]}]}];*)
(*text3=Graphics[{Magenta,Text[Style["\!\(\*SubscriptBox[\(N\), \(B - L\)]\)",14],{Log[10^4],Log[10^-6]}]}];*)


(* ::Input:: *)
(*ppS4=Show[pS4,text1,text2,text3,AspectRatio-> 1,Frame-> True,FrameLabel->{"A","N"},PlotLabel->Style["\[Xi]=0.3,\!\(\*SuperscriptBox[\(\[Lambda]\), \(''\)]\)=0.3, \[Mu]=\!\(\*SubscriptBox[\(m\), \(0\)]\)=\!\(\*SuperscriptBox[\(10\), \(7\)]\) GeV, \!\(\*SubscriptBox[\(M\), OverscriptBox[\(B\), \(~\)]]\)=\!\(\*SuperscriptBox[\(10\), \(4\)]\) GeV, \!\(\*SubscriptBox[\(T\), \(R\)]\)=50 GeV",Black],FrameStyle->Directive[Black,Thick,14],BaseStyle->{Black,Thick,10}]*)


(* ::Input:: *)
(*Rasterize[ppS4,ImageResolution->200]*)


(* ::Input:: *)
(*pS4t=LogLogPlot[{Tscal*T[x]/.trialS4},{x,1,10^7},PlotStyle->{Red}]*)


(* ::Input:: *)
(*pS4y=LogLogPlot[{XB[x]/(x^3*AI[TT]^3*2*Pi^2/45*gS[Log[T[x]*Tscal]]*(T[x]*Tscal)^3)/.trialS4,N\[CapitalDelta]BL[x]/(x^3*AI[TT]^3*2*Pi^2/45*gS[Log[T[x]*Tscal]]*(T[x]*Tscal)^3)/.trialS4},{x,1,10^7},PlotStyle->{{Red,Thickness[0.006]},{Dashed,Blue,Thickness[0.006]}},PlotRange->{{1,10^7},{10^-14,1}}]*)


(* ::Input:: *)
(*Afin=10^7;*)


(* ::Input:: *)
(*28/79*(3000/(1.05 10^(-5)))*((N\[CapitalDelta]BL[Afin]/.trialS4)*TT^3/Afin^3)/(2*Pi^2*100*(T[Afin]*Tscal/.trialS4)^3/45)*)


(* ::Input:: *)
(*Tscal*(T[1.85 10^8])/.trialS2*)


(* ::Input:: *)
(*\[CapitalGamma]BV[\[Lambda]p,mBB,1,m1d,18,1,mBB/0.3]*)


(* ::Input:: *)
(*\[Sigma]vBV[mBB/0.3,mBB,mGG/mBB,m1d,\[Lambda]p,18]*)


(* ::Input:: *)
(*\[Sigma]vdBud[mBB/0.3,1,m1d,\[Lambda]p,1/3,1]*)


(* ::Input:: *)
(*\[Sigma]vuBdd[mBB,mGG/mBB,m1d,\[Lambda]p,1,mBB/0.3]*)


(* ::Input:: *)
(*\[Sigma]vdBud[mBB,mGG/mBB,m1d,\[Lambda]p,1,mBB/0.3]*)


(* ::Input:: *)
(*\[Sigma]vBff[0.3,mBB,m1d]*)


(* ::Input:: *)
(*\[Sigma]vHH[mBB/0.3,mup]*)


(* ::Input:: *)
(*\[Sigma]vBq[mBB/0.3,mBB,mGG,m1d]*)


(* ::Input:: *)
(*\[Sigma]vBGq[mBB/0.3,mBB,mGG,m1d]*)


(* ::Input:: *)
(*\[Epsilon]D[mBB,mGG/mBB,10^6,\[Lambda]p,1/3,18,mBB/5]*)


(* ::Input:: *)
(*mBB=10000.;*)
(*mGG=3000.;*)
(*\[Lambda]p=0.1;*)
(*m1d=10^7;*)
(*mup=10^7;*)
(*BxB=1.;*)
(*TT=10^6;*)
(*TR=50;*)
(*m\[Phi]=10^5;*)


(* ::Input:: *)
(*Clear[trialS5]*)


(* ::Input:: *)
(*trialS5=NDSolve[{Derivative[1][\[CapitalPhi]][a]==-\[CapitalGamma]\[Phi][TR]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(1/2)*AI[TT]^(3/2)*\[CapitalPhi][a],Derivative[1][XB][a]== -\[CapitalGamma]BV[\[Lambda]p,mBB,1,m1d,18,1/3,mBB/(T[a]*Tscal)](Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(1/2)*AI[TT]^(3/2)*(XB[a]-Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)-\[Sigma]vBV[mBB/(T[a]*Tscal),mBB,1,m1d,\[Lambda]p,18]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)*NSMeq[T[a]*Tscal]*(a*AI[TT])^3*(XB[a]-Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)-\[CapitalGamma]bbg[mBB,mGG,m1d,3,1/3,mBB/(T[a]*Tscal)]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(1/2)*AI[TT]^(3/2)*(XB[a]-Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)-\[Sigma]vBGq[mBB/(T[a]*Tscal),mBB,mGG,m1d]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)*(NSMeq[T[a]*Tscal]*(a*AI[TT])^3)*(XB[a]-Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)-\[Sigma]vBq[mBB/(T[a]*Tscal),mBB,mGG,m1d]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)*(XB[a]*Neq[T[a]*Tscal,mGG]*(a*AI[TT])^3-Neq[T[a]*Tscal,mGG]*Neq[T[a]*Tscal,mBB]*(a*AI[TT])^6)-2*(\[Sigma]vBff[mBB/(T[a]*Tscal),mBB,m1d]+\[Sigma]vHH[mBB/(T[a]*Tscal),mup])/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)*(XB[a]^2-Neq[T[a]*Tscal,mBB]^2*(a*AI[TT])^6)+BxB/m\[Phi]*a^(0.5)*AI[TT]^(1.5)*\[CapitalGamma]\[Phi][TR]*\[CapitalPhi][a]*Mpl*\[CapitalLambda][TT]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)]),Derivative[1][T][a]== (-T[a]/(a)+1/3*(1-mBB/m\[Phi]*BxB)*\[CapitalGamma]\[Phi][TR]*\[CapitalLambda][TT]*1/((2*Pi^2/45)*gS[Log[T[a]*Tscal]]*(T[a]*Tscal)^3*(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)]))*a^(-5/2)*AI[TT]^(-3/2)*\[CapitalPhi][a]*Mpl/Tscal),Derivative[1][N\[CapitalDelta]BL][a]== \[Epsilon]D[mBB,mGG/mBB,m1d,\[Lambda]p,1/3,18,mBB/(T[a]*Tscal)]*\[CapitalGamma]BV[\[Lambda]p,mBB,1,m1d,18,1,mBB/(T[a]*Tscal)]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(1/2)*AI[TT]^(3/2)*(XB[a]-Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)+NSMeq[T[a]*Tscal]*(a*AI[TT])^3*(XB[a]-Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)*\[Epsilon]S[mBB,mGG/mBB,m1d,\[Lambda]p,18,mBB/(T[a]*Tscal)]*\[Sigma]vBV[mBB/(T[a]*Tscal),mBB,mGG/mBB,m1d,\[Lambda]p,18]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)-3*Neq[T[a]*Tscal,mBB]*\[CapitalGamma]BV[\[Lambda]p,mBB,1,m1d,2,1/3,mBB/(T[a]*Tscal)]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(1/2)*AI[TT]^(3/2)*(\[Mu]U[T[a]*Tscal,a]+2*\[Mu]D[T[a]*Tscal,a])*1/(T[a]*Tscal)-4*\[Alpha]s/\[Alpha]1*Neq[T[a]*Tscal,mGG]*\[CapitalGamma]BV[\[Lambda]p,mBB,mGG/mBB,m1d,2,1,mBB/(T[a]*Tscal)]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(1/2)*AI[TT]^(3/2)*(\[Mu]U[T[a]*Tscal,a]+2*\[Mu]D[T[a]*Tscal,a])*1/(T[a]*Tscal)-6*NSMeq[T[a]*Tscal]*\[Sigma]vuBdd[mBB,1,m1d,\[Lambda]p,1/3,mBB/(T[a]*Tscal)]*(\[Mu]U[T[a]*Tscal,a]*XB[a]+2*\[Mu]D[T[a]*Tscal,a]*Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)*1/(T[a]*Tscal)/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)-8*\[Alpha]s/\[Alpha]1*NSMeq[T[a]*Tscal]*\[Sigma]vuBdd[mBB,mGG/mBB,m1d,\[Lambda]p,1,mBB/(T[a]*Tscal)]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)*(\[Mu]U[T[a]*Tscal,a]*Neq[T[a]*Tscal,mGG]*(a*AI[TT])^3+2*\[Mu]D[T[a]*Tscal,a]*Neq[T[a]*Tscal,mGG]*(a*AI[TT])^3)*1/(T[a]*Tscal)-12*NSMeq[T[a]*Tscal]*\[Sigma]vdBud[mBB,1,m1d,\[Lambda]p,1/3,mBB/(T[a]*Tscal)]*(\[Mu]D[T[a]*Tscal,a]*XB[a]+(\[Mu]U[T[a]*Tscal,a]+2*\[Mu]D[T[a]*Tscal,a])*Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)*1/(T[a]*Tscal)/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)-16*\[Alpha]s/\[Alpha]1*NSMeq[T[a]*Tscal]*\[Sigma]vdBud[mBB,mGG/mBB,m1d,\[Lambda]p,1,mBB/(T[a]*Tscal)]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)*(\[Mu]D[T[a]*Tscal,a]*Neq[T[a]*Tscal,mGG]*(a*AI[TT])^3+(\[Mu]U[T[a]*Tscal,a]+2*\[Mu]D[T[a]*Tscal,a])*Neq[T[a]*Tscal,mGG]*(a*AI[TT])^3)*1/(T[a]*Tscal),\[CapitalPhi][1]== 10*\[Rho]R[10^6]/Mpl*(AI[TT])^3/\[CapitalLambda][TT],XB[1]== 0.0,T[1]== 10^6/Tscal,N\[CapitalDelta]BL[1]== 0.0},{\[CapitalPhi],XB,T,N\[CapitalDelta]BL},{a,1,10^7},MaxSteps->\[Infinity],MaxStepSize->10^5] *)


(* ::Input:: *)
(*pS5=LogLogPlot[{XB[x]/.trialS5,N\[CapitalDelta]BL[x]/.trialS5,(\[CapitalPhi][x]*Mpl)/.trialS5},{x,1,10^7},PlotStyle->{Red,{Dashed,Magenta},{DotDashed,Purple}},PlotRange->{{1,10^7},{10^-4,1000}}]*)


(* ::Input:: *)
(*pS5t=LogLogPlot[{Tscal*T[x]/.trialS5},{x,1,10^8},PlotStyle->{Red}]*)


(* ::Input:: *)
(*text1=Graphics[{Purple,Text[Style["\!\(\*SubscriptBox[\(\[Xi]\), \(\[CapitalPhi]\)]\)",14],{Log[20],Log[200]}]}];*)
(*text2=Graphics[{Red,Text[Style["\!\(\*SubscriptBox[\(N\), OverscriptBox[\(B\), \(~\)]]\)",14],{Log[100],Log[0.2]}]}];*)
(*text3=Graphics[{Magenta,Text[Style["\!\(\*SubscriptBox[\(N\), \(B - L\)]\)",14],{Log[3 10^4],Log[10^-3]}]}];*)


(* ::Input:: *)
(*ppS5=Show[pS5,text1,text2,text3,AspectRatio-> 1,Frame-> True,FrameLabel->{"A","N"},PlotLabel->Style["\[Xi]=0.3,\!\(\*SuperscriptBox[\(\[Lambda]\), \(''\)]\)=0.3, \!\(\*SubscriptBox[\(m\), \(0\)]\)=\!\(\*SuperscriptBox[\(10\), \(6\)]\) GeV ,\[Mu]=\!\(\*SuperscriptBox[\(10\), \(7\)]\) GeV, \!\(\*SubscriptBox[\(M\), OverscriptBox[\(B\), \(~\)]]\)=\!\(\*SuperscriptBox[\(10\), \(4\)]\) GeV, \!\(\*SubscriptBox[\(T\), \(R\)]\)=50 GeV",Black],FrameStyle->Directive[Black,Thick,14],BaseStyle->{Black,Thick,8}]*)


(* ::Input:: *)
(*Rasterize[ppS5,ImageResolution->200]*)


(* ::Input:: *)
(*pS5y=LogLogPlot[{XB[x]/(x^3*AI[TT]^3*2*Pi^2/45*gS[Log[T[x]*Tscal]]*(T[x]*Tscal)^3)/.trialS5,N\[CapitalDelta]BL[x]/(x^3*AI[TT]^3*2*Pi^2/45*gS[Log[T[x]*Tscal]]*(T[x]*Tscal)^3)/.trialS5},{x,1,10^8},PlotStyle->{{Red,Thickness[0.006]},{Dashed,Blue,Thickness[0.006]}},PlotRange->{{1,10^7},{10^-10,1}}]*)


(* ::Input:: *)
(*text2=Graphics[{Red,Text[Style["\!\(\*SubscriptBox[\(Y\), OverscriptBox[\(B\), \(~\)]]\)",14],{Log[100],Log[0.005]}]}];*)
(*text3=Graphics[{Blue,Text[Style["\!\(\*SubscriptBox[\(Y\), \(B - L\)]\)",14],{Log[3 10^4],Log[2 10^-8]}]}];*)


(* ::Input:: *)
(*ppS5y=Show[pS5y,text1,text2,text3,AspectRatio-> 1,Frame-> True,FrameLabel->{"A","Y"},PlotLabel->Style["\[Xi]=0.3,\!\(\*SuperscriptBox[\(\[Lambda]\), \(''\)]\)=0.3, \!\(\*SubscriptBox[\(m\), \(0\)]\)=\!\(\*SuperscriptBox[\(10\), \(6\)]\) GeV ,\[Mu]=\!\(\*SuperscriptBox[\(10\), \(7\)]\) GeV, \!\(\*SubscriptBox[\(M\), OverscriptBox[\(B\), \(~\)]]\)=\!\(\*SuperscriptBox[\(10\), \(4\)]\) GeV, \!\(\*SubscriptBox[\(T\), \(R\)]\)=50 GeV",Black],FrameStyle->Directive[Black,Thick,14],BaseStyle->{Black,Thick,8}]*)


(* ::Input:: *)
(*Rasterize[ppS5y,ImageResolution->200]*)


(* ::Input:: *)
(*mBB=6000.;*)
(*mGG=2000.;*)
(*\[Lambda]p=0.1;*)
(*m1d=10^6;*)
(*mup=10^7;*)
(*BxB=1.;*)
(*TT=10^6;*)
(*TR=50;*)
(*m\[Phi]=10^5;*)


(* ::Input:: *)
(*Clear[trialS6]*)


(* ::Input:: *)
(*trialS6=NDSolve[{Derivative[1][\[CapitalPhi]][a]==-\[CapitalGamma]\[Phi][TR]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(1/2)*AI[TT]^(3/2)*\[CapitalPhi][a],Derivative[1][XB][a]== -\[CapitalGamma]BV[\[Lambda]p,mBB,1,m1d,18,1/3,mBB/(T[a]*Tscal)](Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(1/2)*AI[TT]^(3/2)*(XB[a]-Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)-\[Sigma]vBV[mBB/(T[a]*Tscal),mBB,1,m1d,\[Lambda]p,18]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)*NSMeq[T[a]*Tscal]*(a*AI[TT])^3*(XB[a]-Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)-\[CapitalGamma]bbg[mBB,mGG,m1d,3,1/3,mBB/(T[a]*Tscal)]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(1/2)*AI[TT]^(3/2)*(XB[a]-Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)-\[Sigma]vBGq[mBB/(T[a]*Tscal),mBB,mGG,m1d]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)*(NSMeq[T[a]*Tscal]*(a*AI[TT])^3)*(XB[a]-Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)-\[Sigma]vBq[mBB/(T[a]*Tscal),mBB,mGG,m1d]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)*(XB[a]*Neq[T[a]*Tscal,mGG]*(a*AI[TT])^3-Neq[T[a]*Tscal,mGG]*Neq[T[a]*Tscal,mBB]*(a*AI[TT])^6)-2*(\[Sigma]vBff[mBB/(T[a]*Tscal),mBB,m1d]+\[Sigma]vHH[mBB/(T[a]*Tscal),mup])/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)*(XB[a]^2-Neq[T[a]*Tscal,mBB]^2*(a*AI[TT])^6)+BxB/m\[Phi]*a^(0.5)*AI[TT]^(1.5)*\[CapitalGamma]\[Phi][TR]*\[CapitalPhi][a]*Mpl*\[CapitalLambda][TT]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)]),Derivative[1][T][a]== (-T[a]/(a)+1/3*(1-mBB/m\[Phi]*BxB)*\[CapitalGamma]\[Phi][TR]*\[CapitalLambda][TT]*1/((2*Pi^2/45)*gS[Log[T[a]*Tscal]]*(T[a]*Tscal)^3*(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)]))*a^(-5/2)*AI[TT]^(-3/2)*\[CapitalPhi][a]*Mpl/Tscal),Derivative[1][N\[CapitalDelta]BL][a]== \[Epsilon]D[mBB,mGG/mBB,m1d,\[Lambda]p,1/3,18,mBB/(T[a]*Tscal)]*\[CapitalGamma]BV[\[Lambda]p,mBB,1,m1d,18,1,mBB/(T[a]*Tscal)]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(1/2)*AI[TT]^(3/2)*(XB[a]-Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)+NSMeq[T[a]*Tscal]*(a*AI[TT])^3*(XB[a]-Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)*\[Epsilon]S[mBB,mGG/mBB,m1d,\[Lambda]p,18,mBB/(T[a]*Tscal)]*\[Sigma]vBV[mBB/(T[a]*Tscal),mBB,mGG/mBB,m1d,\[Lambda]p,18]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)-3*Neq[T[a]*Tscal,mBB]*\[CapitalGamma]BV[\[Lambda]p,mBB,1,m1d,2,1/3,mBB/(T[a]*Tscal)]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(1/2)*AI[TT]^(3/2)*(\[Mu]U[T[a]*Tscal,a]+2*\[Mu]D[T[a]*Tscal,a])*1/(T[a]*Tscal)-4*\[Alpha]s/\[Alpha]1*Neq[T[a]*Tscal,mGG]*\[CapitalGamma]BV[\[Lambda]p,mBB,mGG/mBB,m1d,2,1,mBB/(T[a]*Tscal)]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(1/2)*AI[TT]^(3/2)*(\[Mu]U[T[a]*Tscal,a]+2*\[Mu]D[T[a]*Tscal,a])*1/(T[a]*Tscal)-6*NSMeq[T[a]*Tscal]*\[Sigma]vuBdd[mBB,1,m1d,\[Lambda]p,1/3,mBB/(T[a]*Tscal)]*(\[Mu]U[T[a]*Tscal,a]*XB[a]+2*\[Mu]D[T[a]*Tscal,a]*Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)*1/(T[a]*Tscal)/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)-8*\[Alpha]s/\[Alpha]1*NSMeq[T[a]*Tscal]*\[Sigma]vuBdd[mBB,mGG/mBB,m1d,\[Lambda]p,1,mBB/(T[a]*Tscal)]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)*(\[Mu]U[T[a]*Tscal,a]*Neq[T[a]*Tscal,mGG]*(a*AI[TT])^3+2*\[Mu]D[T[a]*Tscal,a]*Neq[T[a]*Tscal,mGG]*(a*AI[TT])^3)*1/(T[a]*Tscal)-12*NSMeq[T[a]*Tscal]*\[Sigma]vdBud[mBB,1,m1d,\[Lambda]p,1/3,mBB/(T[a]*Tscal)]*(\[Mu]D[T[a]*Tscal,a]*XB[a]+(\[Mu]U[T[a]*Tscal,a]+2*\[Mu]D[T[a]*Tscal,a])*Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)*1/(T[a]*Tscal)/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)-16*\[Alpha]s/\[Alpha]1*NSMeq[T[a]*Tscal]*\[Sigma]vdBud[mBB,mGG/mBB,m1d,\[Lambda]p,1,mBB/(T[a]*Tscal)]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)*(\[Mu]D[T[a]*Tscal,a]*Neq[T[a]*Tscal,mGG]*(a*AI[TT])^3+(\[Mu]U[T[a]*Tscal,a]+2*\[Mu]D[T[a]*Tscal,a])*Neq[T[a]*Tscal,mGG]*(a*AI[TT])^3)*1/(T[a]*Tscal),\[CapitalPhi][1]== 10*\[Rho]R[10^6]/Mpl*(AI[TT])^3/\[CapitalLambda][TT],XB[1]== 0.0,T[1]== 10^6/Tscal,N\[CapitalDelta]BL[1]== 0.0},{\[CapitalPhi],XB,T,N\[CapitalDelta]BL},{a,1,10^7},MaxSteps->\[Infinity],MaxStepSize->10^5] *)


(* ::Input:: *)
(*pS6=LogLogPlot[{XB[x]/.trialS6,N\[CapitalDelta]BL[x]/.trialS5,(\[CapitalPhi][x]*Mpl)/.trialS6},{x,1,10^7},PlotStyle->{Red,{Dashed,Magenta},{DotDashed,Purple}},PlotRange->{{1,10^7},{10^-4,1000}}]*)


(* ::Input:: *)
(*pS6t=LogLogPlot[{Tscal*T[x]/.trialS6},{x,1,10^7},PlotStyle->{Red}]*)


(* ::Input:: *)
(*text1=Graphics[{Purple,Text[Style["\!\(\*SubscriptBox[\(\[Xi]\), \(\[CapitalPhi]\)]\)",14],{Log[20],Log[200]}]}];*)
(*text2=Graphics[{Red,Text[Style["\!\(\*SubscriptBox[\(N\), OverscriptBox[\(B\), \(~\)]]\)",14],{Log[100],Log[0.2]}]}];*)
(*text3=Graphics[{Magenta,Text[Style["\!\(\*SubscriptBox[\(N\), \(B - L\)]\)",14],{Log[3 10^4],Log[10^-3]}]}];*)


(* ::Input:: *)
(*ppS6=Show[pS6,text1,text2,text3,AspectRatio-> 1,Frame-> True,FrameLabel->{"A","N"},PlotLabel->Style["\[Xi]=0.3,\!\(\*SuperscriptBox[\(\[Lambda]\), \(''\)]\)=0.3, \!\(\*SubscriptBox[\(m\), \(0\)]\)=\!\(\*SuperscriptBox[\(10\), \(6\)]\) GeV ,\[Mu]=\!\(\*SuperscriptBox[\(10\), \(7\)]\) GeV, \!\(\*SubscriptBox[\(M\), OverscriptBox[\(B\), \(~\)]]\)=6 TeV, \!\(\*SubscriptBox[\(T\), \(R\)]\)=50 GeV",Black],FrameStyle->Directive[Black,Thick,14],BaseStyle->{Black,Thick,8}]*)


(* ::Input:: *)
(*Rasterize[ppS6,ImageResolution->200]*)


(* ::Input:: *)
(*pS6y=LogLogPlot[{XB[x]/(x^3*AI[TT]^3*2*Pi^2/45*gS[Log[T[x]*Tscal]]*(T[x]*Tscal)^3)/.trialS6,N\[CapitalDelta]BL[x]/(x^3*AI[TT]^3*2*Pi^2/45*gS[Log[T[x]*Tscal]]*(T[x]*Tscal)^3)/.trialS6},{x,1,10^8},PlotStyle->{{Red,Thickness[0.006]},{Dashed,Blue,Thickness[0.006]}},PlotRange->{{1,10^7},{10^-10,1}}]*)


(* ::Input:: *)
(*text2=Graphics[{Red,Text[Style["\!\(\*SubscriptBox[\(Y\), OverscriptBox[\(B\), \(~\)]]\)",14],{Log[100],Log[0.005]}]}];*)
(*text3=Graphics[{Blue,Text[Style["\!\(\*SubscriptBox[\(Y\), \(B - L\)]\)",14],{Log[3 10^4],Log[2 10^-8]}]}];*)


(* ::Input:: *)
(*ppS6y=Show[pS6y,text1,text2,text3,AspectRatio-> 1,Frame-> True,FrameLabel->{"A","Y"},PlotLabel->Style["\[Xi]=0.3,\!\(\*SuperscriptBox[\(\[Lambda]\), \(''\)]\)=0.3, \!\(\*SubscriptBox[\(m\), \(0\)]\)=\!\(\*SuperscriptBox[\(10\), \(6\)]\) GeV ,\[Mu]=\!\(\*SuperscriptBox[\(10\), \(7\)]\) GeV, \!\(\*SubscriptBox[\(M\), OverscriptBox[\(B\), \(~\)]]\)=6 TeV, \!\(\*SubscriptBox[\(T\), \(R\)]\)=50 GeV",Black],FrameStyle->Directive[Black,Thick,14],BaseStyle->{Black,Thick,8}]*)


(* ::Input:: *)
(*Rasterize[ppS6y,ImageResolution->200]*)


(* ::Chapter:: *)
(*Bino - Wino Case*)


(* ::Text:: *)
(*This scenario is baryogenesis via leptogenesis.*)


(* ::Section:: *)
(*RPC coannihilation Bino - Wino into two higgses*)


(* ::Input:: *)
(*IBW[x_?NumericQ,\[Omega]_?NumericQ]:=Assuming[x \[Element] Reals && x >0 && \[Omega] \[Element] Reals && \[Omega] >0,NIntegrate[(z^2-x^2*(1+\[Omega])^2)^(3/2)*(z^2-x^2*(1-\[Omega])^2)^(1/2)*BesselK[1,z],{z,x*(1+\[Omega]),Infinity}]]*)


(* ::Input:: *)
(*\[Sigma]vBWHH[x_,\[Omega]_,\[Mu]_]=Piecewise[{{Pi*\[Alpha]1*\[Alpha]2/(32*x^4*\[Omega]^2*BesselK[2,x]*BesselK[2,\[Omega]*x]*\[Mu]^2)*IBW[x,\[Omega]],(x*\[Omega])<= 100},{Pi*\[Alpha]1*\[Alpha]2/(32*\[Mu]^2)*12*Sqrt[\[Omega]]*1/x,(x*\[Omega])>100}}];*)


(* ::Section:: *)
(*RPC coannihilation Bino - Higgs into Wino higgs*)


(* ::Input:: *)
(*IBH[x_?NumericQ,\[Omega]_?NumericQ]:=Assuming[x \[Element] Reals && x >0 && \[Omega] \[Element] Reals && \[Omega] >0,NIntegrate[z^(-4)*(z^2+\[Omega]^2*x^2)*(z^2+x^2)*(z^2-\[Omega]^2*x^2)*(z^2-x^2)*BesselK[1,z]*BesselK[1,z],{z,x,Infinity}]]*)


(* ::Input:: *)
(*\[Sigma]vBHWH[x_,\[Omega]_,\[Mu]_]=Piecewise[{{Pi*\[Alpha]1*\[Alpha]2/(64*x^2*BesselK[2,x]*\[Mu]^2)*IBH[x,\[Omega]],(\[Omega]*x)<= 100},{0.,(\[Omega]*x)>100}}];*)


(* ::Input:: *)
(*\[Sigma]vBHWH[20,0.2,10^6]*)


(* ::Section:: *)
(*RPC coannihilation Wino - Higgs into Bino - higgs*)


(* ::Input:: *)
(*Clear[IWH]*)


(* ::Input:: *)
(*IWH[x_?NumericQ,\[Omega]_?NumericQ]:=Assuming[x \[Element] Reals && x >0 && \[Omega] \[Element] Reals && \[Omega] >0,NIntegrate[z^(-4)*(z^2+\[Omega]^2*x^2)*(z^2+x^2)*(z^2-\[Omega]^2*x^2)*(z^2-x^2)*BesselK[1,z],{z,\[Omega]*x,Infinity}]]*)


(* ::Input:: *)
(*Clear[\[Sigma]vWHBH]*)


(* ::Input:: *)
(*\[Sigma]vWHBH[x_,\[Omega]_,\[Mu]_]=Piecewise[{{Pi*\[Alpha]1*\[Alpha]2/(64*x^2*\[Omega]^2*BesselK[2,\[Omega]*x]*\[Mu]^2)*IWH[x,\[Omega]],(\[Omega]*x)<=100},{Pi*\[Alpha]1*\[Alpha]2/(64*100^2*\[Omega]^2*BesselK[2,\[Omega]*100]*\[Mu]^2)*IWH[100/\[Omega],\[Omega]],(\[Omega]*x)>100}}];*)


(* ::Section:: *)
(*RPC pair annihilation of the WINO*)


(* ::Input:: *)
(*IWW[x_?NumericQ]:=6/(16*x^2*BesselK[2,x]^2)*NIntegrate[2*z^2*((-Sqrt[1-(4 x^2)/z^2] z^2 (86 x^2+7 z^2)+24 (-4 x^4+4 x^2 z^2+z^4) Log[(1+Sqrt[1-(4 x^2)/z^2])/(1-Sqrt[1-(4 x^2)/z^2])])/(24 \[Pi] z^4))*BesselK[1,z],{z,2*x,\[Infinity]}]*)


(* ::Input:: *)
(*\[Sigma]vWW[m2_,x_]=(4*Pi*\[Alpha]2)^2/m2^2*Piecewise[{{IWW[x],x<=100},{IWW[100],x>100}}];*)


(* ::Input:: *)
(*\[Sigma]vWW[3000,20]*)


(* ::Section:: *)
(*RPC decay rate into Wino (thermal average)*)


(* ::Input:: *)
(*\[CapitalGamma]ffW[m1_,msq_,n_,q_,x_]=Piecewise[{{\[Alpha]1*\[Alpha]2*q^2*n/(384*Pi)*m1^5/msq^4*BesselK[1,x]/BesselK[2,x],x<= 100},{\[Alpha]1*\[Alpha]2*q^2*n/(384*Pi)*m1^5/msq^4,x>100}}];*)
(*\[CapitalGamma]hhW[m1_,\[Mu]_,x_]=Piecewise[{{\[Alpha]1*\[Alpha]2/(96*Pi)*m1^3/\[Mu]^2*BesselK[1,x]/BesselK[2,x],x<= 100},{\[Alpha]1*\[Alpha]2/(96*Pi)*m1^3/\[Mu]^2,x>100}}];*)


(* ::Section:: *)
(*RPC single annihilation into a gluino and a SM fermion*)


(* ::Input:: *)
(*I5[x_?NumericQ,y_?NumericQ]:=1/(x^4*BesselK[2,x])*NIntegrate[(z^2-y^2)/z^2*(z^2-x^2)^2*(z^2-y^2)*(y^2*(2*x^2+z^2)+z^2*(8*z^2+x^2))/z^4*BesselK[1,z],{z,x,Infinity}]*)


(* ::Input:: *)
(*\[Sigma]vBWq[x_,m1_,m2_,msq_]=Piecewise[{{27/(64)*4*Pi*\[Alpha]1*\[Alpha]2/(27)*(m1^2/msq^4)*1/8*I5[x,m2/m1*x],x<= 500},{27/(64)*4*Pi*\[Alpha]1*\[Alpha]2/(27)*(m1^2/msq^4)*1/8*I5[500,m2/m1*500],x> 500}}];*)


(* ::Input:: *)
(*I5[500,0.3*500]*)


(* ::Input:: *)
(*\[Sigma]vBWq[501,mBB,mWW,m1d]*)


(* ::Input:: *)
(*\[Sigma]vWq[x_,m1_,msq_]=Piecewise[{{27/64*Pi*\[Alpha]1*\[Alpha]2/(27)*(m1^2/msq^4)*(2*(BesselK[4,x]/BesselK[2,x])+1),x<= 100},{27/64*Pi*\[Alpha]1*\[Alpha]2/(27)*(m1^2/msq^4)*(3+12 (1/x)+30 (1/x)^2),x>100}}];*)


(* ::Section:: *)
(*Asymmetryes*)


(* ::Input:: *)
(*\[CapitalDelta]\[CapitalGamma]tot[m1_,\[Xi]_,msq_,\[Lambda]_,n_,x_]=Piecewise[{{3/16*9/4*\[Alpha]2*\[Alpha]1/(432*Pi^2)*n*\[Lambda]^2*\[Xi]*m1^7/msq^6*Kh1[\[Xi]^2]*BesselK[1,x]/BesselK[2,x],x<= 100},{3/16*9/4*\[Alpha]2*\[Alpha]1/(432*Pi^2)*n*\[Lambda]^2*\[Xi]*m1^7/msq^6*Kh1[\[Xi]^2],x>100}}];*)
(*I\[CapitalDelta]\[CapitalSigma][x_?NumericQ,\[Xi]_?NumericQ]:=1/(x^4*BesselK[2,x])*NIntegrate[(z^2-\[Xi]^2*x^2)^2/z^2*(z^2-x^2)^2*BesselK[1,z],{z,x,Infinity}];*)
(*\[CapitalDelta]\[Sigma]B[m1_,r\[Omega]_,msq_,\[Lambda]_,n_,x_]=Piecewise[{{81/64*n*\[Alpha]2*\[Alpha]1/(128)*\[Lambda]^2*m1^4/msq^6*r\[Omega]*I\[CapitalDelta]\[CapitalSigma][x,r\[Omega]],x<= 100},{81/64*n*\[Alpha]2*\[Alpha]1/(128)*\[Lambda]^2*m1^4/msq^6*r\[Omega]*I\[CapitalDelta]\[CapitalSigma][100,r\[Omega]],x>100}}];*)


(* ::Input:: *)
(*Ilqd[x_?NumericQ,\[Xi]_?NumericQ]:=1/(\[Xi]^4*x^4*BesselK[2,\[Xi]*x])*NIntegrate[z^2*(z^2-\[Xi]^2*x^2)^2*BesselK[1,z],{z,\[Xi]*x,Infinity}]*)
(*Iqld[x_?NumericQ,\[Xi]_?NumericQ]:=1/(\[Xi]^4*x^4*BesselK[2,\[Xi]*x])*NIntegrate[(z^2-\[Xi]^2*x^2)*(2*z^4-z^2*\[Xi]^2*x^2-\[Xi]^4*x^4)*BesselK[1,z],{z,\[Xi]*x,Infinity}]*)


(* ::Input:: *)
(*\[Sigma]vqBld[m1_,\[Xi]_,msq_,\[Lambda]_,q_,x_]=Piecewise[{{\[Alpha]1/(216*Pi)*\[Lambda]^2*q^2*m1^2*\[Xi]^2/msq^4*Iqld[x,\[Xi]],(x*\[Xi])<= 700},{\[Alpha]1/(216*Pi)*\[Lambda]^2*q^2*m1^2*\[Xi]^2/msq^4*Iqld[700/\[Xi],\[Xi]],(x*\[Xi])> 700}}];*)
(*\[Sigma]vlBqd[m1_,\[Xi]_,msq_,\[Lambda]_,q_,x_]=Piecewise[{{\[Alpha]1/(36*Pi)*\[Lambda]^2*q^2*m1^2*\[Xi]^2/msq^4*Ilqd[x,\[Xi]],(x*\[Xi])<= 700},{\[Alpha]1/(36*Pi)*\[Lambda]^2*q^2*m1^2*\[Xi]^2/msq^4*Ilqd[700/\[Xi],\[Xi]],(x*\[Xi])>700}}];*)


(* ::Input:: *)
(*gg=8.*7/8;*)
(*gw=2.*7/8;*)
(*gstar=110.;*)
(*Mpl=1.22*10^(19);*)
(*gh=2.;*)
(*mh=126.;*)


(* ::Input:: *)
(*NBuc=3.;*)


(* ::Input:: *)
(*\[Mu]L[T_,a_]=(-4/3*NBuc-(14*NBuc^2+9*NBuc)/(6*NBuc+3))^(-1)*N\[CapitalDelta]BL[a]/T^2;*)
(*\[Mu]Q[T_,a_]=-1/3*(-4/3*NBuc-(14*NBuc^2+9*NBuc)/(6*NBuc+3))^(-1)*N\[CapitalDelta]BL[a]/T^2;*)
(*\[Mu]D[T_,a_]=38./79.*N\[CapitalDelta]BL[a]/T^2;*)


(* ::Input:: *)
(*\[Epsilon]D[m1_,\[Xi]_,msq_,\[Lambda]_,q_,n_,x_]=\[CapitalDelta]\[CapitalGamma]tot[m1,\[Xi],msq,\[Lambda],n,x]/\[CapitalGamma]BV[\[Lambda],m1,1,msq,n,q,x];*)
(*\[Epsilon]S[m1_,r\[Omega]_,msq_,\[Lambda]_,n_,x_]=\[CapitalDelta]\[Sigma]B[m1,r\[Omega],msq,\[Lambda],n,x]/(54*\[Sigma]vqBld[m1,r\[Omega],msq,\[Lambda],1,x]+27*\[Sigma]vlBqd[m1,r\[Omega],msq,\[Lambda],1,x]);*)


(* ::Input:: *)
(*mBB=10000.;*)
(*mWW=3000.;*)
(*\[Lambda]p=0.1;*)
(*m1d=10^6;*)
(*mup=10^8;*)
(*BxB=1.;*)
(*TT=10^6;*)
(*TR=50;*)
(*m\[Phi]=10^5;*)


(* ::Input:: *)
(*trialW1=NDSolve[{Derivative[1][\[CapitalPhi]][a]==-\[CapitalGamma]\[Phi][TR]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(1/2)*AI[TT]^(3/2)*\[CapitalPhi][a],Derivative[1][XB][a]== -\[CapitalGamma]BV[\[Lambda]p,mBB,1,m1d,18,1/3,mBB/(T[a]*Tscal)](Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(1/2)*AI[TT]^(3/2)*(XB[a]-Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)-(27*\[Sigma]vqBld[mBB,1,m1d,\[Lambda]p,1,mBB/(T[a]*Tscal)]+27*\[Sigma]vqBld[mBB,1,m1d,\[Lambda]p,1,mBB/(T[a]*Tscal)]+27*\[Sigma]vlBqd[mBB,1,m1d,\[Lambda]p,1,mBB/(T[a]*Tscal)])/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)*NSMeq[T[a]*Tscal]*(a*AI[TT])^3*(XB[a]-Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)-(\[CapitalGamma]ffW[mBB,m1d,3,1/2,mBB/(T[a]*Tscal)]+\[CapitalGamma]hhW[mBB,mup,mBB/(T[a]*Tscal)])/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(1/2)*AI[TT]^(3/2)*(XB[a]-Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)-(\[Sigma]vBWq[mBB/(T[a]*Tscal),mBB,mWW,m1d]+\[Sigma]vBHWH[mBB/(T[a]*Tscal),mWW/mBB,mup])/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)*(NSMeq[T[a]*Tscal]*(a*AI[TT])^3)*(XB[a]-Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)-(\[Sigma]vWq[mBB/(T[a]*Tscal),mBB,m1d]+\[Sigma]vBWHH[mBB/(T[a]*Tscal),mWW/mBB,mup])/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)*(XB[a]*Neq[T[a]*Tscal,mWW]*(a*AI[TT])^3-Neq[T[a]*Tscal,mWW]*Neq[T[a]*Tscal,mBB]*(a*AI[TT])^6)-2*(\[Sigma]vBff[mBB/(T[a]*Tscal),mBB,m1d]+\[Sigma]vHH[mBB/(T[a]*Tscal),mup])/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)*(XB[a]^2-Neq[T[a]*Tscal,mBB]^2*(a*AI[TT])^6)+BxB/m\[Phi]*a^(0.5)*AI[TT]^(1.5)*\[CapitalGamma]\[Phi][TR]*\[CapitalPhi][a]*Mpl*\[CapitalLambda][TT]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)]),Derivative[1][T][a]== (-T[a]/(a)+1/3*(1-mBB/m\[Phi]*BxB)*\[CapitalGamma]\[Phi][TR]*\[CapitalLambda][TT]*1/((2*Pi^2/45)*gS[Log[T[a]*Tscal]]*(T[a]*Tscal)^3*(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)]))*a^(-5/2)*AI[TT]^(-3/2)*\[CapitalPhi][a]*Mpl/Tscal),Derivative[1][N\[CapitalDelta]BL][a]== \[Epsilon]D[mBB,mWW/mBB,m1d,\[Lambda]p,1/3,18,mBB/(T[a]*Tscal)]*\[CapitalGamma]BV[\[Lambda]p,mBB,1,m1d,18,1,mBB/(T[a]*Tscal)]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(1/2)*AI[TT]^(3/2)*(XB[a]-Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)+NSMeq[T[a]*Tscal]*(a*AI[TT])^3*(XB[a]-Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)*\[Epsilon]S[mBB,mWW/mBB,m1d,\[Lambda]p,18,mBB/(T[a]*Tscal)]*\[Sigma]vBV[mBB/(T[a]*Tscal),mBB,1,m1d,\[Lambda]p,18]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)-3*Neq[T[a]*Tscal,mBB]*\[CapitalGamma]BV[\[Lambda]p,mBB,1,m1d,2,1/3,mBB/(T[a]*Tscal)]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(1/2)*AI[TT]^(3/2)*(9*\[Mu]L[T[a]*Tscal,a]+3*\[Mu]Q[T[a]*Tscal,a]-3*\[Mu]D[T[a]*Tscal,a])*1/(T[a]*Tscal)-\[Alpha]2/(4*\[Alpha]1)*Neq[T[a]*Tscal,mWW]*\[CapitalGamma]BV[\[Lambda]p,mBB,mWW/mBB,m1d,2,1,mBB/(T[a]*Tscal)]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(1/2)*AI[TT]^(3/2)*(9*\[Mu]L[T[a]*Tscal,a]+3*\[Mu]Q[T[a]*Tscal,a]-3*\[Mu]D[T[a]*Tscal,a])*1/(T[a]*Tscal)-6*NSMeq[T[a]*Tscal]*\[Sigma]vlBqd[mBB,1,m1d,\[Lambda]p,1,mBB/(T[a]*Tscal)]*(2*Neq[T[a]*Tscal,mWW]*(a*AI[TT])^3*9*\[Mu]L[T[a]*Tscal,a]-2*Neq[T[a]*Tscal,mWW]*(a*AI[TT])^3*(3*\[Mu]Q[T[a]*Tscal,a]-3*\[Mu]D[T[a]*Tscal,a]))*1/(T[a]*Tscal)/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)-\[Alpha]2/(4*\[Alpha]1)*NSMeq[T[a]*Tscal]*\[Sigma]vlBqd[mBB,1,m1d,\[Lambda]p,1,mBB/(T[a]*Tscal)]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)*(2*Neq[T[a]*Tscal,mWW]*(a*AI[TT])^3*9*\[Mu]L[T[a]*Tscal,a]-2*Neq[T[a]*Tscal,mWW]*(a*AI[TT])^3*(3*\[Mu]Q[T[a]*Tscal,a]-3*\[Mu]D[T[a]*Tscal,a]))*1/(T[a]*Tscal)-3*NSMeq[T[a]*Tscal]*\[Sigma]vqBld[mBB,1,m1d,\[Lambda]p,1,mBB/(T[a]*Tscal)]*(2*XB[a]*3*\[Mu]D[T[a]*Tscal,a]-2*Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3*(3*\[Mu]Q[T[a]*Tscal,a]+9*\[Mu]L[T[a]*Tscal,a]))*1/(T[a]*Tscal)/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)-3*\[Alpha]2/(4*\[Alpha]1)*NSMeq[T[a]*Tscal]*\[Sigma]vqBld[mBB,1,m1d,\[Lambda]p,1,mBB/(T[a]*Tscal)]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)*(2*Neq[T[a]*Tscal,mWW]*(a*AI[TT])^3*3*\[Mu]D[T[a]*Tscal,a]-2*Neq[T[a]*Tscal,mWW]*(a*AI[TT])^3*(3*\[Mu]Q[T[a]*Tscal,a]+9*\[Mu]L[T[a]*Tscal,a]))*1/(T[a]*Tscal)-3*NSMeq[T[a]*Tscal]*\[Sigma]vqBld[mBB,1,m1d,\[Lambda]p,1,mBB/(T[a]*Tscal)]*(2*XB[a]*3*\[Mu]Q[T[a]*Tscal,a]-2*Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3*(3*\[Mu]D[T[a]*Tscal,a]-9*\[Mu]L[T[a]*Tscal,a]))*1/(T[a]*Tscal)/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)-3*\[Alpha]2/(4*\[Alpha]1)*NSMeq[T[a]*Tscal]*\[Sigma]vqBld[mBB,1,m1d,\[Lambda]p,1,mBB/(T[a]*Tscal)]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)*(2*Neq[T[a]*Tscal,mWW]*(a*AI[TT])^3*3*\[Mu]Q[T[a]*Tscal,a]-2*Neq[T[a]*Tscal,mWW]*(a*AI[TT])^3*(3*\[Mu]D[T[a]*Tscal,a]-9*\[Mu]L[T[a]*Tscal,a]))*1/(T[a]*Tscal),\[CapitalPhi][1]== 10*\[Rho]R[10^6]/Mpl*(AI[TT])^3/\[CapitalLambda][TT],XB[1]== 0.0,T[1]== 10^6/Tscal,N\[CapitalDelta]BL[1]== 0.0},{\[CapitalPhi],XB,T,N\[CapitalDelta]BL},{a,1,10^7},MaxSteps->\[Infinity],MaxStepSize->10^5] *)


(* ::Input:: *)
(*pSW1=LogLogPlot[{XB[x]/.trialW1,Abs[N\[CapitalDelta]BL[x]]/.trialW1,(\[CapitalPhi][x]*Mpl)/.trialW1},{x,1,10^7},PlotStyle->{Red,{Dashed,Magenta},{DotDashed,Purple}},PlotRange->{{1,10^7},{10^-4,1000}}]*)


(* ::Input:: *)
(*Afin=10^7;*)


(* ::Input:: *)
(*28/79*(3000/(1.05 10^(-5)))*((N\[CapitalDelta]BL[Afin]/.trialW1)*TT^3/Afin^3)/(2*Pi^2*100*(T[Afin]*Tscal/.trialW1)^3/45)*)


(* ::Input:: *)
(*pW1y=LogLogPlot[{XB[x]/(x^3*AI[TT]^3*2*Pi^2/45*gS[Log[T[x]*Tscal]]*(T[x]*Tscal)^3)/.trialW1,N\[CapitalDelta]BL[x]*10^5/(x^3*AI[TT]^3*2*Pi^2/45*gS[Log[T[x]*Tscal]]*(T[x]*Tscal)^3)/.trialW1},{x,1,10^7},PlotStyle->{{Red,Thickness[0.006]},{Dashed,Blue,Thickness[0.006]}},PlotRange->{{5,10^7},{10^-10,1}}]*)


(* ::Input:: *)
(*text2=Graphics[{Red,Text[Style["\!\(\*SubscriptBox[\(Y\), OverscriptBox[\(B\), \(~\)]]\)",14],{Log[100],Log[0.005]}]}];*)
(*text3=Graphics[{Blue,Text[Style["\!\(\*SubscriptBox[\(Y\), \(B - L\)]\)",14],{Log[10^6],Log[2 10^-4]}]}];*)


(* ::Input:: *)
(*ppW1y=Show[pW1y,text2,text3,AspectRatio-> 1,Frame-> True,FrameLabel->{"A","Y","","\!\(\*SubscriptBox[\(Y\), \(B - L\)]\)\[Cross]\!\(\*SuperscriptBox[\(10\), \(5\)]\)"},PlotLabel->Style["\!\(\*SuperscriptBox[\(\[Lambda]\), \(''\)]\)=0.3, \!\(\*SubscriptBox[\(m\), \(0\)]\)=\!\(\*SuperscriptBox[\(10\), \(6\)]\) GeV ,\[Mu]=\!\(\*SuperscriptBox[\(10\), \(8\)]\) GeV, \!\(\*SubscriptBox[\(M\), OverscriptBox[\(B\), \(~\)]]\)=10 TeV,\!\(\*SubscriptBox[\(M\), OverscriptBox[\(W\), \(~\)]]\)=3 TeV,\!\(\*SubscriptBox[\(T\), \(R\)]\)=50 GeV",Black],FrameStyle->Directive[Black,Thick,14],BaseStyle->{Black,Thick,8}]*)


(* ::Input:: *)
(*Rasterize[ppW1y,ImageResolution->200]*)


(* ::Input:: *)
(*mBB=10000.;*)
(*mWW=3000.;*)
(*\[Lambda]p=0.1;*)
(*m1d=10^6;*)
(*mup=10^8;*)
(*BxB=1.;*)
(*TT=10^6;*)
(*TR=200;*)
(*m\[Phi]=10^5;*)


(* ::Input:: *)
(*trialW2=NDSolve[{Derivative[1][\[CapitalPhi]][a]==-\[CapitalGamma]\[Phi][TR]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(1/2)*AI[TT]^(3/2)*\[CapitalPhi][a],Derivative[1][XB][a]== -\[CapitalGamma]BV[\[Lambda]p,mBB,1,m1d,18,1/3,mBB/(T[a]*Tscal)](Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(1/2)*AI[TT]^(3/2)*(XB[a]-Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)-(27*\[Sigma]vqBld[mBB,1,m1d,\[Lambda]p,1,mBB/(T[a]*Tscal)]+27*\[Sigma]vqBld[mBB,1,m1d,\[Lambda]p,1,mBB/(T[a]*Tscal)]+27*\[Sigma]vlBqd[mBB,1,m1d,\[Lambda]p,1,mBB/(T[a]*Tscal)])/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)*NSMeq[T[a]*Tscal]*(a*AI[TT])^3*(XB[a]-Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)-(\[CapitalGamma]ffW[mBB,m1d,3,1/2,mBB/(T[a]*Tscal)]+\[CapitalGamma]hhW[mBB,mup,mBB/(T[a]*Tscal)])/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(1/2)*AI[TT]^(3/2)*(XB[a]-Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)-(\[Sigma]vBWq[mBB/(T[a]*Tscal),mBB,mWW,m1d]+\[Sigma]vBHWH[mBB/(T[a]*Tscal),mWW/mBB,mup])/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)*(NSMeq[T[a]*Tscal]*(a*AI[TT])^3)*(XB[a]-Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)-(\[Sigma]vWq[mBB/(T[a]*Tscal),mBB,m1d]+\[Sigma]vBWHH[mBB/(T[a]*Tscal),mWW/mBB,mup])/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)*(XB[a]*Neq[T[a]*Tscal,mWW]*(a*AI[TT])^3-Neq[T[a]*Tscal,mWW]*Neq[T[a]*Tscal,mBB]*(a*AI[TT])^6)-2*(\[Sigma]vBff[mBB/(T[a]*Tscal),mBB,m1d]+\[Sigma]vHH[mBB/(T[a]*Tscal),mup])/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)*(XB[a]^2-Neq[T[a]*Tscal,mBB]^2*(a*AI[TT])^6)+BxB/m\[Phi]*a^(0.5)*AI[TT]^(1.5)*\[CapitalGamma]\[Phi][TR]*\[CapitalPhi][a]*Mpl*\[CapitalLambda][TT]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)]),Derivative[1][T][a]== (-T[a]/(a)+1/3*(1-mBB/m\[Phi]*BxB)*\[CapitalGamma]\[Phi][TR]*\[CapitalLambda][TT]*1/((2*Pi^2/45)*gS[Log[T[a]*Tscal]]*(T[a]*Tscal)^3*(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)]))*a^(-5/2)*AI[TT]^(-3/2)*\[CapitalPhi][a]*Mpl/Tscal),Derivative[1][N\[CapitalDelta]BL][a]== \[Epsilon]D[mBB,mWW/mBB,m1d,\[Lambda]p,1/3,18,mBB/(T[a]*Tscal)]*\[CapitalGamma]BV[\[Lambda]p,mBB,1,m1d,18,1,mBB/(T[a]*Tscal)]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(1/2)*AI[TT]^(3/2)*(XB[a]-Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)+NSMeq[T[a]*Tscal]*(a*AI[TT])^3*(XB[a]-Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3)*\[Epsilon]S[mBB,mWW/mBB,m1d,\[Lambda]p,18,mBB/(T[a]*Tscal)]*\[Sigma]vBV[mBB/(T[a]*Tscal),mBB,1,m1d,\[Lambda]p,18]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)-3*Neq[T[a]*Tscal,mBB]*\[CapitalGamma]BV[\[Lambda]p,mBB,1,m1d,2,1/3,mBB/(T[a]*Tscal)]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(1/2)*AI[TT]^(3/2)*(9*\[Mu]L[T[a]*Tscal,a]+3*\[Mu]Q[T[a]*Tscal,a]-3*\[Mu]D[T[a]*Tscal,a])*1/(T[a]*Tscal)-\[Alpha]2/(4*\[Alpha]1)*Neq[T[a]*Tscal,mWW]*\[CapitalGamma]BV[\[Lambda]p,mBB,mWW/mBB,m1d,2,1,mBB/(T[a]*Tscal)]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(1/2)*AI[TT]^(3/2)*(9*\[Mu]L[T[a]*Tscal,a]+3*\[Mu]Q[T[a]*Tscal,a]-3*\[Mu]D[T[a]*Tscal,a])*1/(T[a]*Tscal)-6*NSMeq[T[a]*Tscal]*\[Sigma]vlBqd[mBB,1,m1d,\[Lambda]p,1,mBB/(T[a]*Tscal)]*(2*Neq[T[a]*Tscal,mWW]*(a*AI[TT])^3*9*\[Mu]L[T[a]*Tscal,a]-2*Neq[T[a]*Tscal,mWW]*(a*AI[TT])^3*(3*\[Mu]Q[T[a]*Tscal,a]-3*\[Mu]D[T[a]*Tscal,a]))*1/(T[a]*Tscal)/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)-\[Alpha]2/(4*\[Alpha]1)*NSMeq[T[a]*Tscal]*\[Sigma]vlBqd[mBB,1,m1d,\[Lambda]p,1,mBB/(T[a]*Tscal)]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)*(2*Neq[T[a]*Tscal,mWW]*(a*AI[TT])^3*9*\[Mu]L[T[a]*Tscal,a]-2*Neq[T[a]*Tscal,mWW]*(a*AI[TT])^3*(3*\[Mu]Q[T[a]*Tscal,a]-3*\[Mu]D[T[a]*Tscal,a]))*1/(T[a]*Tscal)-3*NSMeq[T[a]*Tscal]*\[Sigma]vqBld[mBB,1,m1d,\[Lambda]p,1,mBB/(T[a]*Tscal)]*(2*XB[a]*3*\[Mu]D[T[a]*Tscal,a]-2*Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3*(3*\[Mu]Q[T[a]*Tscal,a]+9*\[Mu]L[T[a]*Tscal,a]))*1/(T[a]*Tscal)/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)-3*\[Alpha]2/(4*\[Alpha]1)*NSMeq[T[a]*Tscal]*\[Sigma]vqBld[mBB,1,m1d,\[Lambda]p,1,mBB/(T[a]*Tscal)]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)*(2*Neq[T[a]*Tscal,mWW]*(a*AI[TT])^3*3*\[Mu]D[T[a]*Tscal,a]-2*Neq[T[a]*Tscal,mWW]*(a*AI[TT])^3*(3*\[Mu]Q[T[a]*Tscal,a]+9*\[Mu]L[T[a]*Tscal,a]))*1/(T[a]*Tscal)-3*NSMeq[T[a]*Tscal]*\[Sigma]vqBld[mBB,1,m1d,\[Lambda]p,1,mBB/(T[a]*Tscal)]*(2*XB[a]*3*\[Mu]Q[T[a]*Tscal,a]-2*Neq[T[a]*Tscal,mBB]*(a*AI[TT])^3*(3*\[Mu]D[T[a]*Tscal,a]-9*\[Mu]L[T[a]*Tscal,a]))*1/(T[a]*Tscal)/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)-3*\[Alpha]2/(4*\[Alpha]1)*NSMeq[T[a]*Tscal]*\[Sigma]vqBld[mBB,1,m1d,\[Lambda]p,1,mBB/(T[a]*Tscal)]/(Sqrt[1/(3*Mpl^2)]*Sqrt[(mBB*XB[a]+(Pi^2*gR[Log[T[a]*Tscal]])/90*(T[a]*Tscal)^4*(a*AI[TT])^(3)+\[CapitalLambda][TT]*\[CapitalPhi][a]*Mpl)])*a^(-5/2)*AI[TT]^(-3/2)*(2*Neq[T[a]*Tscal,mWW]*(a*AI[TT])^3*3*\[Mu]Q[T[a]*Tscal,a]-2*Neq[T[a]*Tscal,mWW]*(a*AI[TT])^3*(3*\[Mu]D[T[a]*Tscal,a]-9*\[Mu]L[T[a]*Tscal,a]))*1/(T[a]*Tscal),\[CapitalPhi][1]== 10*\[Rho]R[10^6]/Mpl*(AI[TT])^3/\[CapitalLambda][TT],XB[1]== 0.0,T[1]== 10^6/Tscal,N\[CapitalDelta]BL[1]== 0.0},{\[CapitalPhi],XB,T,N\[CapitalDelta]BL},{a,1,10^7},MaxSteps->\[Infinity],MaxStepSize->10^5] *)


(* ::Input:: *)
(*pS7t=LogLogPlot[{Tscal*T[x]/.trialW2},{x,1,10^7},PlotStyle->{Red}]*)


(* ::Input:: *)
(*pSW2=LogLogPlot[{XB[x]/.trialW2,N\[CapitalDelta]BL[x]/.trialW2,(\[CapitalPhi][x]*Mpl)/.trialW2},{x,1,10^7},PlotStyle->{Red,{Dashed,Magenta},{DotDashed,Purple}},PlotRange->{{1,10^7},{10^-4,1000}}]*)


(* ::Input:: *)
(*Afin=10^7;*)


(* ::Input:: *)
(*28/79*(3000/(1.05 10^(-5)))*((N\[CapitalDelta]BL[Afin]/.trialW2)*TT^3/Afin^3)/(2*Pi^2*100*(T[Afin]*Tscal/.trialW2)^3/45)*)


(* ::Input:: *)
(*pW2y=LogLogPlot[{XB[x]/(x^3*AI[TT]^3*2*Pi^2/45*gS[Log[T[x]*Tscal]]*(T[x]*Tscal)^3)/.trialW2,N\[CapitalDelta]BL[x]*10^5/(x^3*AI[TT]^3*2*Pi^2/45*gS[Log[T[x]*Tscal]]*(T[x]*Tscal)^3)/.trialW2},{x,1,10^7},PlotStyle->{{Red,Thickness[0.006]},{Dashed,Blue,Thickness[0.006]}},PlotRange->{{5,10^7},{10^-10,1}}]*)


(* ::Input:: *)
(*text2=Graphics[{Red,Text[Style["\!\(\*SubscriptBox[\(Y\), OverscriptBox[\(B\), \(~\)]]\)",14],{Log[100],Log[0.005]}]}];*)
(*text3=Graphics[{Blue,Text[Style["\!\(\*SubscriptBox[\(Y\), \(B - L\)]\)",14],{Log[10^6],Log[3 10^-4]}]}];*)


(* ::Input:: *)
(*ppW2y=Show[pW2y,text2,text3,AspectRatio-> 1,Frame-> True,FrameLabel->{"A","Y","","\!\(\*SubscriptBox[\(Y\), \(B - L\)]\)\[Cross]\!\(\*SuperscriptBox[\(10\), \(5\)]\)"},PlotLabel->Style["\!\(\*SuperscriptBox[\(\[Lambda]\), \(''\)]\)=0.3, \!\(\*SubscriptBox[\(m\), \(0\)]\)=\!\(\*SuperscriptBox[\(10\), \(6\)]\) GeV ,\[Mu]=\!\(\*SuperscriptBox[\(10\), \(8\)]\) GeV, \!\(\*SubscriptBox[\(M\), OverscriptBox[\(B\), \(~\)]]\)=10 TeV,\!\(\*SubscriptBox[\(M\), OverscriptBox[\(W\), \(~\)]]\)=3 TeV,\!\(\*SubscriptBox[\(T\), \(R\)]\)=200 GeV",Black],FrameStyle->Directive[Black,Thick,14],BaseStyle->{Black,Thick,8}]*)


(* ::Input:: *)
(*Rasterize[ppW2y,ImageResolution->200]*)
