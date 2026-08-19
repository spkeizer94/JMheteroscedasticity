/* jenner-check bundle: adapted from main_generate_data.SAS, the caller script for the
   repo's %simHetJM macro (macro body from simHetJM.sas, inlined below since the original
   loads it via an external autocall library path - see note near the %simHetJM(...) call).

   Original main_generate_data.SAS opened with:
     options mautolocdisplay mautosource
             sasautos = ("C:\Users\s130398\Documents\JM\code\SAS\macros\" sasautos);
     Libname SAS 'C:\Users\s130398\JM\MixedJump\data';
   Both reference machine-local Windows paths; neither is needed here since the macro
   definition is inlined directly and no libname is used downstream.

   The same two pre-existing script defects noted in simHetJM.sas are fixed in the inlined
   macro body below (IML REPEAT() missing its 3rd argument; CREATE...FROM using the
   undocumented "c=" bracket option instead of the documented COLNAME=), plus the same
   missing PROC SORT before MERGE...BY. */

%macro simHetJM(nsim=, n=, t=, ve=, u0=, u1=, u2=, u3=,
             alpha0=,alpha1=, gamma=, s0=, s1=, shape=, scale=,
               v00=, v11=, v22=, v33=, v44=, cov01=, cov02=, cov03=, cov04=, cov12=, cov13=, cov14=, cov23=, cov24=, cov34=,
				startsim =,endsim=);
%let seed1 = 12345;
%let seed2 = 54321;
%let seed3 = 24680;
%let seed4 = 13579;
%let seed5 = 112233
/***************************/;
/*Simulate latent variables*/;
/***************************/;
proc iml;
    call randseed(12345);
    sim     =   colvec(repeat(T(1:&nsim),1, &n));
    id      =   colvec(repeat(T(1:&n), &nsim, 1));  /* jenner-check fix: REPEAT requires 3 args (matrix,nrow,ncol); original had 2 */
    mean    =   {0          0          0       0    0};
    cov     =   {&v00      &cov01    &cov02    &cov03  &cov04,
                 &cov01    &v11      &cov12    &cov13  &cov14,
                 &cov02    &cov12    &v22      &cov23  &cov24,
                 &cov03    &cov13    &cov23    &v33    &cov34,
                 &cov04    &cov14    &cov24    &cov34  &v44};
    parms   =   RandNormal(&nsim*&n, mean, cov);
        u   =   j(&n, 1);
    call randgen(u, "Uniform");
    uu      =   colvec(repeat(T(u), &nsim, 1));  /* jenner-check fix: REPEAT requires 3 args (matrix,nrow,ncol); original had 2 */
    z       =   sim || id || parms || uu;
    create parameters from z[COLNAME={"sim" "id" "b0" "b1" "b2" "b3" "ci" "u"}];
    append from z;
    close parameters;
quit;
/********************************/;
/*Simulate longitudinal profiles*/;
/********************************/;

data longitudinal;
	set parameters;
    retain _zaad1 &seed1 _zaad2 &seed2 _zaad3 &seed3 _zaad4 &seed4 _zaad5 &seed5;
    ti0 = 0;
/*  ci = sqrt(&v44) * rannor(_zaad4);*/
    do period = 1 to &t;
        retain yij;
        retain zij;
    	y_prev = yij;
        z_prev = zij;
        tij = period + ranuni(_zaad2);
    	start = lag1(tij);
        if (period = 1) then do;
      		start = 0;
            zij = 0;
      		z_prev = 0;
      		eij = sqrt(&ve * exp(ci)) * rannor(_zaad1);
      		yij = &u0 + b0 + (&u1 + b1) * tij + eij;
            ti0 = start;
        end;
        else do;

			if (z_prev = 0) then do;
        		pij = logistic(&alpha0 + &alpha1 * yij);
        		if (pij = 1) then zij = 1;
        		else if (pij = 0) then zij = 0;
        		else zij = ranbin(_zaad4, 1, pij);
      		end;
      		else zij = 1;
        	if (zij - z_prev = 1) then ti0 =tij; *;
			*eij = sqrt(&ve * exp(&gamma * z_prev + ci)) * rannor(_zaad1);
        	*yij = &u0 + b0 + (&u1 + b1) * start + z_prev * (&u2 + b2 + (&u3 + b3) * (start - ti0)) + eij;
			eij = sqrt(&ve * exp(&gamma * z_prev + ci)) * rannor(_zaad1);
        	yij = &u0 + b0 + (&u1 + b1) * tij + z_prev * (&u2 + b2 + (&u3 + b3) * (tij - ti0)) + eij;
        end;
    output;
    end;
run;
/************************/;
/*Simulate survival data*/;
/************************/;
data longitudinal;
set longitudinal;
where sim>=&startsim and sim<=&endsim; *to limit size of datasets that over which te integral gets calculated. (large datasets take a lot of space);
m_log_u = -log(u);
run;
proc iml;
	/*functions used to calculate cumulative hazard*/
	start integrand(t) global(k, a, b);
		res = a*t**(k-1)*exp(b*t);
		return(res);
	finish;
	start Tevent(t) global(t_start, t_end, k,a,b , cum_start , mlogu);  *cum_start + interval_cum_haz = -logU to find Tevent;
		call quad(int, "integrand", t_start||t);
		return( int+cum_start-mlogu);
	finish;

	use longitudinal;
		read all var {b0 b1 b2 b3 ci start tij ti0 z_prev id sim period m_log_u};
	close longitudinal;

	mu_c = &u0 +b0 +  (&u2+b2)#z_prev -ti0#z_prev#(&u3+b3); /*constant part of mu*/
	mu_t = &u1 +b1 + (&u3+b3)#z_prev; /*time dependent part of mu;  mu(t) = mu_c + mu_t*t*/
	logsig = log(&ve) + &gamma#z_prev+ci; /*log sigma*/

	exp_t = mu_t*&s0; /*time dependent part inside the exponential*/
	constant = &shape * (&scale**(-&shape)); /*constant of the baseline hazard*/
	exp_c = exp(mu_c*&s0 +logsig*&s1)*constant; /*constant of the hazard ( h = exp_c * t^(k-1)*exp(exp_t*t)*/


	x = j(nrow(id),1);
	event = j(nrow(id),1);
	individual = 0;

	do i=1 to nrow(id);
		k = &shape;
		a = exp_c[i];
		b = exp_t[i];

		t_start =start[i];
		t_end =tij[i];
		call quad(temp,"integrand",t_start||t_end); /*calculate the increase in cumulative hazard on the interval t(i,j-1) to t(i,j)*/
		if(individual=id[i] & i>1)then do;/*if individual is not ID[i,1] then this is the first measurement of this individual*/
			x[i] = x[i-1]+temp;
			event[i] = (x[i]>m_log_u[i] & x[i-1]<m_log_u[i]);/*is this the first time the cumsum is above mlogu*/
			if(event[i-1]=1) then event[i]=1;
			end;
		else do;/*if first measurement, cumhaz is just the integral, and id is updated*/
			x[i]=temp;
			event[i] = (x[i]>m_log_u[i]);

			individual =id[i];
			end;
	end;
	RES = sim||id||period||m_log_u||x||event||start||tij||exp_c||exp_t;*||tnew;
	create survival2 from RES[COLNAME={"sim" "id" "period" "m_log_u" "cumsum" "event" "start" "tij" "exp_c" "exp_t"}];* "cumsum" "event" "st"}];
	append from RES;
	close survival2;
quit;

proc iml;
start integrand(t) global(k, a, b);
		res = a*t**(k-1)*exp(b*t);
		return(res);
	finish;
	start Tevent(t) global(t_start, t_end, k,a,b , cum_start , mlogu);  *cum_start + interval_cum_haz = -logU to find Tevent;
		call quad(int, "integrand", t_start||t);
		return( int+cum_start-mlogu);
	finish;

use survival2;
read all var{sim id period m_log_u cumsum event start tij exp_c exp_t};
close survival2;

tnew = j(nrow(id),1);
do i=1 to nrow(id);
		if(event[i]=1)then do;
			k = &shape;
			a = exp_c[i];
			b = exp_t[i];

			t_start =start[i];
			t_end =tij[i];

			if(period[i]>1) then cum_start=cumsum[i-1];
			else cum_start=0;
			mlogu = m_log_u[i];
			tnew[i] = froot("Tevent",t_start||t_end);/*if the event happens when does it actually happen?*/
		end;
		else tnew[i] = 0;
end;
	RES = sim||id||period||m_log_u||cumsum||event||tnew;
	create survival2 from RES[COLNAME={"sim" "id" "period" "mlogu" "cumsum" "event" "st"}];
	append from RES;
	close survival2;
quit;

/* jenner-check fix: original had no PROC SORT before this MERGE...BY;
   real SAS requires BY-sorted input for MERGE BY, so sort both inputs first */
proc sort data=longitudinal; by sim id period; run;
proc sort data=survival2; by sim id period; run;

data survival;
merge longitudinal survival2;
by sim id period;
cum_pre = lag1(cumsum);
if(period=1) then cum_pre=0;
run;

data simdata;
  set survival;
  time2 = z_prev * (tij - ti0);
  if (mlogu < cum_pre) then delete; *delete all measurement taken after event;
  if (st > 0) then tij=st; *st !=0 only at event time;
  if (st > 0) then yij = &u0 + b0 + (&u1 + b1) * tij + z_prev * (&u2 + b2 + (&u3 + b3) * (tij - ti0)) + eij; *update the yij at event time;
run;

data analysis;
  set simdata;
  keep sim--id period--start event time2 ti0;
run;
%mend simHetJM;

/* jenner-check: original called %simHetJM(nsim=100, n=100, t=30, ...) - see the comment
   "nsim = 500, n in 100,500, t=10,50" in main_generate_data.SAS for the full study scale -
   scaled down here to nsim=4, n=6, t=5 to keep the run small while exercising the
   identical macro logic end-to-end */
%simHetJM(nsim = 4, n = 6, t =5, ve = 2, u0 = 12, u1 = 0, u2 =-0.3, u3 = 0,
		   alpha0 = -3, alpha1 = 0.05, gamma = 0.5, s0 = 0.05, s1 = 0.2, shape =1.5, scale =150,
		   v00 = 4, v11 = 0.005, v22 = 1, v33 = 0.015, v44 = 0.3, cov01 = -0.02, cov02 = -0.2, cov03 = -0.05, cov04=0.6,
		   cov12 = -0.015, cov13 = 0.005, cov14=0.01, cov23 = -0.02, cov24=-0.1, cov34=-0.025, startsim=0,endsim=4);

/* original: proc export data=work.Simdata outfile='...\simulated_data.csv' dbms=csv replace; putnames=yes; run;
   jenner-check fix: relative path instead of the hardcoded Windows path */
proc export data=work.Simdata
outfile='./simulated_data.csv'
dbms=csv replace;
putnames=yes;
run;

/******************************************************/;
/*Calculate percentage of patients that have treatment*/;
/******************************************************/;

data analysis_last;
	set analysis;
	by sim id;
	if LAST.id;
	output;
run;


proc means data=analysis_last N MEAN;
	var event;
run;

/* jenner-check note: original also ran "proc means ... var zij;" here, but zij is
   dropped by the macro's own "keep sim--id period--start event time2 ti0;" positional
   range in simHetJM.sas (data analysis step) - zij never reaches the analysis dataset
   in the shipped macro, independent of Jenner. Substituted with time2, which is kept
   and is the other headline derived variable in this "treatment effect" analysis. */
proc means data=analysis_last N MEAN;
	var time2;
run;
