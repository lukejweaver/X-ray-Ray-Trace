/*
* SPDC
NOTE: NO phase change upon reflection included yet!!!!
*/

#include <stdio.h>
#include <string.h>
#include <unistd.h>
#include <stdlib.h>
#include <getopt.h>
#include <math.h>
#include <time.h>
#include "ray.h"
#include "rng-double.h"
#define PI 3.14159265358979323846264338327

// The parameters needed for the energy function
static const int NUMBREAKS = 3;
static const double RHODIAMOND = 3.52; // (g/cm^3)
static const double METERCONVERSION = 100.0; // (cm/m)
static const double PLANCKSCONST = 4.135667696E-15; // (eV*s)
static const double C = 2.99792458E8; // (m/s)
static const double LAMBDAREF = (C*PLANCKSCONST)/1000.0; // (m)
static const double MUENPARAMS[] = {
	2642.9468157288966,
	-2.6134742879397224,
	2.7626072561542202E-11,
	0.2179359360037202,
	1.0358669667182707,
	2.739117109789407E-12,
	0.4377032266044193,
	0.36280852287399196,
	6.048610390536666E-10,
	0.7866647477547761,
	-0.3101628461979977
}; // Absorption
static const double MUATTPARAMS[] = {
	230699.73978300326,
	-1.717181651248473,
	5.934102415677961E-11,
	0.35189163580621663,
	1.6658486439969178,
	5.884579692822573E-10,
	3.2167028541046983,
	-0.8070688393321273,
	1.2133079865574828E-13,
	0.4235414637764387,
	-0.30045716769404335
}; // Attenuation

enum {
	ABS, // Absorbance
	ATT  // Attenuation
};

enum {
        GAUSSIAN,
        UNIFORM,
        NONE
};

enum {
	R_SEED,
	R_DOUBLE,
	R_FREE
};

enum {
	Geometric,
	Complete,
	Ignore_NonLinear
};

static double as2a(const double AlphaS, const double a) {
  return 2*acos(a*sin(AlphaS)/sqrt(pow(a,2)-2*a*cos(AlphaS)+1));
}

static double as2ai(const double AlphaS, const double a) {
  return acos((2*a-(1+pow(a,2))*cos(AlphaS))/(1+pow(a,2)-2*a*cos(AlphaS)));
}

static double Calc_AlphaS_Min(const double maxAlphaS, const double a) {
  const double Alpha = as2a(maxAlphaS, a);

  return Alpha - maxAlphaS;
}

static double I_preCDF(const double AlphaS, const double a, const int CS_Method) {
	double ICS;
	switch (CS_Method)
	{
		case Geometric:
			ICS = 1/a*(log(fabs(1 - a*cos(AlphaS))) + (1 - pow(a, 2))/2/(1 - a*cos(AlphaS)));
			break;
		case Ignore_NonLinear:
			const double Term1 = 4.0/3.0/pow(1 - a*cos(AlphaS), 3);
    		const double Term2 = (1 - pow(a, 2))/pow(1 - a*cos(AlphaS), 4);
    		const double Term3 = pow(1 - pow(a, 2), 2)/5.0/pow(1 - a*cos(AlphaS), 5);
    		const double prefix = -pow(1 - pow(a, 2), 3)/(32.0 * a);
    		ICS = prefix*(Term1 - Term2 + Term3);
			break;
		default:
			fprintf(stderr, "Unknown CS_Method: %d\n", CS_Method);
			ICS = -1;  // Error case
	}
    return ICS;
}

static double I_DRV(const double AlphaS, const double a, const int CS_Method) {
	double CS;
	switch (CS_Method)
	{
		case Geometric:
			CS = sin(AlphaS)*(1/(1 - a*cos(AlphaS)) - (1 - pow(a, 2))/2/pow((1 - a*cos(AlphaS)), 2));
			break;
		case Ignore_NonLinear:
			const double prefix = pow(1 - pow(a, 2), 3)/32.0;
    		const double Term1 = pow(1 + pow(a, 2) - 2*a*cos(AlphaS), 2);
    		const double Term2 = pow(1 - a*cos(AlphaS), 6);
    		CS = prefix*Term1/Term2*sin(AlphaS);
			break;
		default:
			fprintf(stderr, "Unknown CS_Method: %d\n", CS_Method);
			CS = -1;  // Error case
	}
    return CS;
  return 1/(1-a*cos(AlphaS))-(1-pow(a,2))/2/pow((1-a*cos(AlphaS)),2);
}

static double Newton_Raphson(
		const double u,
		const double a,
		const double minAlphaS,
		const double maxAlphaS,
		const double Eps,
		const int nIter,
		const int CS_Method
	) {
	double AlphaS;
	if (CS_Method == Complete) {
		AlphaS = acos((2*u-1-a)/(2*a*u-1-a));
		AlphaS = fmin(fmax(AlphaS, minAlphaS), maxAlphaS);
	} else if (CS_Method == Geometric || CS_Method == Ignore_NonLinear) {
		AlphaS      	   = acos(a);
  		double AlphaS_Prev = AlphaS;
  		double I_minAlphaS = I_preCDF(minAlphaS, a, CS_Method);
  		double I_maxAlphaS = I_preCDF(maxAlphaS, a, CS_Method);
  		double Norm_Factor = I_maxAlphaS - I_minAlphaS;
  		double I_AlphaS    = 0;
  		for (int j = 1; j <= nIter; j++)
    	{
      		if (j==nIter)
				fprintf(stderr,"Warning: loop counter has exceeded the maximum limit!\n");
      
      		I_AlphaS = I_preCDF(AlphaS, a, CS_Method);
      		AlphaS_Prev = AlphaS;
      		AlphaS = AlphaS - (I_AlphaS-I_minAlphaS-u*Norm_Factor)/I_DRV(AlphaS, a, CS_Method);
      		if (fabs(AlphaS_Prev - AlphaS) < Eps) break;
    	}
	} else {
		// TODO: Right now, uses the same method for Geometric and Ignore_NonLinear. Implement bespoke
		//		clauses for these
		AlphaS = acos(a);
	}
      
  return AlphaS;
}

static double* rand_double(const int c, const int n) {
/* 
   An encapsulation object that returns a pointer to an array of double precision
   random numbers.  The idea is to decouple the random number generator from the
   rest of the code, making a change of random number generators easier.
   if c = R_SEED, then n = seed value
   if c = R_DOUBLE, then n = # of returned doubles
   if c = R_FREE, then n = void
*/	
	static int length = 1024; //default length
	static int index = -1;
	static double *rand_array = NULL;
	
	switch (c) {

		case R_SEED:
		ranf_start(n);
		index = 0;
		return NULL;
		break;

		case R_DOUBLE:
		if (index < 0) //initialize 
			rand_double(R_SEED, time(NULL));
		if (rand_array == NULL) 
			rand_array = malloc(length * sizeof(double));
			// NOTE: should really check return value from malloc
		if (n >= length) {
			free(rand_array);
			length = n;
			rand_array = malloc(length * sizeof(double));
			index = 0;
		}			
		if ((index == 0) || (n + index >= length)) {
			ranf_array(rand_array,length);
			index = 0;
		}
		index = index + n;		
		return rand_array + index - n; 
		//ok I could add a variable to make math easier
		break;

		case R_FREE:
		free(rand_array);
		return NULL;
		
		default:
		return NULL;
	}
	return NULL;	
}


// Our inputs are energy and the parameters for the broken power law (which will always be 11)
// It is a magic number, but we only need 11 total parameters:
// 		p_0: Amplitude
// 		P_1: First power law slope
// 		P_2-P4: Second power law params
// 		...
/**
 *
 * @param wavelength wavelength in m of the photon
 * @param interactionParams
 * @return The linear decay coefficient of photon
 */
static double brokenPowerLawFit(const double wavelength, const double interactionParams[]) {
	double attenuationCoefficient = interactionParams[0]*pow(LAMBDAREF/wavelength, interactionParams[1]);

	double prevSlope = interactionParams[1];
	for (int i = 1; i <= NUMBREAKS; i++) {
		const int baseParamIdx = 2 + 3*(i - 1);

		const double Eb = interactionParams[baseParamIdx];
		const double s = interactionParams[baseParamIdx + 1];
		const double nextSlope = interactionParams[baseParamIdx + 2];

		attenuationCoefficient *= pow(1.0 + pow(Eb/wavelength, 1/s), s*(nextSlope - prevSlope));
		prevSlope = nextSlope;
	}

	return attenuationCoefficient;
}

/**
 *
 * @param wavelength Wavelength in m of the photon
 * @param interactionType The type of interaction from ENUM {ABS, ATT}
 * @return The linear decay coefficient of photon
 */
static double linearInteractionCoefficient(const double wavelength, const int interactionType) {
	switch (interactionType) {
		case ATT:
			return brokenPowerLawFit(wavelength, MUATTPARAMS)*RHODIAMOND*METERCONVERSION;
		case ABS:
			return brokenPowerLawFit(wavelength, MUENPARAMS)*RHODIAMOND*METERCONVERSION;
		default:
			fprintf(stderr, "Unexpected argument. Accepted Values: {ABS, ATT} \n");
			return 0.0;
	}
}

// CDF scaled to the max length of the ray path
// 		obtained from integrating the distribution function.
static double lengthFromProbability(const double lMax, const double wavelength) {
	const double *p = rand_double(R_DOUBLE,1);
	const double interactionCoefficient = linearInteractionCoefficient(wavelength, ABS);

	return -log(1-p[0]*(1-exp(-interactionCoefficient*lMax)))/(interactionCoefficient);
}

// PDF NOT scaled to the max length of the ray path because
// 		now we care about whether or not it is attenuated
// 		while we previously assumed it was absorbed and dared to
// 		ask the question of WHERE it was absorbed.
static double probabilityFromLength(const double lTravelled, const double wavelength) {
	const double interactionCoefficient = linearInteractionCoefficient(wavelength, ATT);

	return 1 - exp(-interactionCoefficient*lTravelled);
}

static double gauss_rand() {

        //creates 0 mean & unit sigma gaussian random numbers
        //using Box-Muller transform (there are better methods)
        double dist;
        double *var;
        do {
                var = rand_double(R_DOUBLE,2);
                var[0] = 2.0*var[0]-1.0;
                var[1] = 2.0*var[1]-1.0;
                dist = (var[0]*var[0]) + (var[1]*var[1]);
        } while (dist >= 1.0 || dist == 0.0);
        const double mag = sqrt(-2.0 * log(dist) / dist);
        dist = mag*var[0];
        return dist;
}

static void show_help(const char *s)
{
printf("Syntax: %s [options]\n\n", s);

printf("Creates a parallelogram crystal and propagates all rays to the crystal.\n"
"Some rays in crystal aperture decay into two smaller energy rays, and it sets all rays outside\n"
"crystal aperture to 0 intensity. The crystal is defined by the parallelogram\n"
"with vertices p0, p1, p2, and (p0 + p1 + p2).\n"
"Note: all values are metric.\n"
"\n"
"  -h, --help                     Display this help message.\n"
"  -i, --input=<file>             Input filename. Default: stdin.\n"
"  -o, --output=<file>            Output filename. Default: stdout.\n"
"      --P0='[x,y,z]'             First vertex (default = [0,0,0].\n"
"      --P1='[x,y,z]'             Second vertex (default = [1,0,0].\n"
"      --P2='[x,y,z]'             Third vertex (default = [0,1,0].\n"
"  -m  --miller='[mh,mk,ml]'      Miller index (default = [1,1,1]. \n"
"  -l  --arange='[amin,amax]'     specified Alpha range (default = [0,PI].\n"
"      --uG='[x,y,z]'  	          Unit vector of the reciprocal lattice vector (default ==> unit(Normal)).\n"
"  -p  --arange='[amin,amax]'     specified Alpha range (default = [0,PI].\n"
"  -r                             RockinCurve.\n"
"  --seed=<num>                   Seed for random number generator (default is current time)\n"
"  -z, --zero                     Enables propagation of 0 intensity rays\n"
"  -f, --RandomRotate             Switch K1 and k2 randomly\n"
"  "
"                                 By default not propaged.\n" 
"\n");
}

int main(int argc, char *argv[])
{

	/* initial variable */
	//file stuff
	FILE *in = stdin;
	FILE *out = stdout;
	char *inFileName = NULL;
	char *outFileName = NULL;
	// input options stuff
	int c;
	double Eps = 1e-9;
	int nIter = 1000;
	int seed = time(NULL);
	int useZero = 0;

	double length = 0.5;
	// Define our plane vectors as well as the back plane (using L as a placeholder)
	Vector P0 = make_vector(0.0, 0.0, 0.0);
	Vector P1 = make_vector(1.0, 0.0, 0.0);
	Vector P2 = make_vector(0.0, 1.0, 0.0);
	Vector P0_back, P1_back, P2_back;
	
	// Miller indices and lattice constant for the crystal
	int mh = 4; // Note: these are fixed, change later
	int mk = 0;
	int ml = 0;
	double latticeConstant = 3.57e-10;
	double minAlphaS = 0;
	double maxAlphaS = PI;
	double sigmarock = 0;
	// To allow for a non-normal crystal, we allow the user to input any unit vector 
	Vector UG = make_vector(0.0, 0.0, 0.0);
	double angRange = 2*PI;
	double angBias = 0;
	double CS_Method = Complete;
	int RandomRotate = 0;
	// math stuff
	Vector B1, B2, B1unitV, B2unitV, Normal; //basis vectors & normal 
	double B1mag, B2mag;
	FILE *Alpha_file;


	/* Long options */
        const struct option longopts[] = {
        {"help",              0, NULL,               'h'},
        {"input",             1, NULL,               'i'},
		{"output",            1, NULL,               'o'},
		{"uG",                1, NULL,               't'},
		{"P0",                1, NULL,               'u'},
		{"P1",                1, NULL,               'v'},
		{"P2",                1, NULL,               'w'},
		{"miller",            1, NULL,               'm'},
		{"lattice",           1, NULL,               'l'},
		{"arange",            1, NULL,               'p'},
		{"sigmarock",         1, NULL,               'r'},
		{"angRange",          1, NULL,               'g'},
		{"angBias",           1, NULL,               'd'},
		{"csmethod",          1, NULL,               'c'},
		{"seed",              1, NULL,               's'},
		{"RandomRotate",      0, NULL,		     	 'f'},
		{"zero",              0, NULL,               'z'},
		{0, 0, NULL, 0}
	};

	 /* Short options */
        while ((c = getopt_long(argc, argv, "hi:o:u:v:w:m:l:p:r:g:d:c:s:z",
                longopts, NULL)) != -1)
        {

            switch (c)
			{

			case 'h' :
				show_help(argv[0]);
				return 0;

			case 'i' :
				inFileName = strdup(optarg);
				break;

			case 'o' :
				outFileName = strdup(optarg);
				break;

			case 't' :
				sscanf(optarg,"[%le,%le,%le]", &UG.x, &UG.y, &UG.z);
				break;
			
			case 'u' :
				sscanf(optarg,"[%le,%le,%le]", &P0.x, &P0.y, &P0.z);
				break;

			case 'v' :
				sscanf(optarg,"[%le,%le,%le]", &P1.x, &P1.y, &P1.z);
				break;

			case 'w' :
				sscanf(optarg,"[%le,%le,%le]", &P2.x, &P2.y, &P2.z);
				break;
			
			case 'm':
   				sscanf(optarg, "[%d,%d,%d]", &mh, &mk, &ml);
    			break;

			case 'l':
            	latticeConstant = strtod(optarg,NULL);
                break;
			
			case 'p' :
                sscanf(optarg,"%le", &maxAlphaS);
                break;

			case 'r':
                sigmarock = strtod(optarg,NULL);
                break;	

			case 'g':
                angRange = strtod(optarg,NULL)*PI/180;
                break;

			case 'd':
                angBias = strtod(optarg,NULL)*PI/180;
                break;

			case 'c' :
				CS_Method = atoi(optarg);
				break;
			
			case 'f':
                RandomRotate = 1;
                break;

			case 's' :
				seed = atoi(optarg);
				break;

			case 'z' :
				useZero = 1;
				break;

			default :
                fprintf(stderr,"Unexpected argument \n");
                show_help(argv[0]);
                return 1;

		}
	}

	/* set random seed */
	rand_double(R_SEED, seed);
	
	//calculate cross product sanity check
	Normal = cross(sub(P1,P0),sub(P2,P0));

	fprintf(stderr,"Normal: %g %g %g\n", unit(Normal).x, unit(Normal).y, unit(Normal).z);
	fprintf(stderr,"G: %g %g %g\n", UG.x, UG.y, UG.z);

	// We say that means we are at default!
	if (magnitude(UG) == 0.0) {
		UG = unit(Normal);
	}
	
	if (magnitude(Normal) == 0.0) {  //see if points are collinear
		fprintf(stderr,"Error points are collinear!\n");
		return 1;
	}

	// Calc Normal and use it to define our back plane as well
	Normal = unit(Normal);
	P0_back = sub(P0, mult(Normal, length));
	P1_back = sub(P1, mult(Normal, length));
	P2_back = sub(P2, mult(Normal, length));

	/* open files if necessary */
	if ( inFileName != NULL ) {
		in = fopen(inFileName, "rb");
		if ( in == NULL ) {
			fprintf(stderr,"Failed to open input file: %s!\n", inFileName);
			return 1;
		}
		free(inFileName);
	}

	if ( outFileName != NULL ) {
		out = fopen(outFileName, "wb");
		if ( out == NULL ) {
			fprintf(stderr,"Failed to open output file: %s!\n", outFileName);
			return 1;
		}
		free(outFileName);
	}

	/* calculate unit basis vectors */
	B1 = sub(P1,P0);
	B1unitV = unit(B1);
	B1mag = magnitude(B1);
	B2 = sub(P2,P0);
	B2unitV = unit(B2);
	B2mag = magnitude(B2);

	/* open a file for recording p_values */	
	Alpha_file = fopen("Alpha_Values.txt", "w");
	if (Alpha_file == NULL) {
        printf("File does not exist!");
        return 1;
   	}		
    
    
	/* loop over vectors */
	while (!feof(in)) {				
		double distance, m, n, point_B1, point_B2, B1_B2;		
		Ray myRay;
		c = read_ray(in, &myRay);
		if (c != 0) {
			if (feof(in)) break;
			fprintf(stderr,"Unexpected error reading input file!\n");
			return 1;
		}
		Vector point;
		
		myRay.v = unit(myRay.v); //make the direction a unit vector
		
		/* check if using 0 or skip */
		if (useZero == 0 && myRay.i == 0.0) {
			write_ray(out, myRay);
			continue;
		}

		/* check ray is not parallel to crystal */
		if (dot(myRay.v,Normal) == 0.0) {
			fprintf(stderr,"Warning: Ray %lu propagates parallel to"
			 " crystal surface!\n Skipping ray, but copying it to output.\n", myRay.ray);
			write_ray(out, myRay);
			continue;
		} 

		//calculate distance from the location point in myRay to 
		//aperture plane along pR_DOUBLEropagation direction
		distance = dot(sub(P0,myRay.pos),Normal)/dot(myRay.v,Normal);
		if (distance < 0.0) {
			fprintf(stderr,"Warning Ray %lu is further then the crystal's surface"
			 " back propagating to crystal.\n", myRay.ray);
		}
		myRay.pos = add(myRay.pos,mult(myRay.v,distance));
		myRay.l = myRay.l + distance;

		//calculate where myRay.pos is with respect to P0 & basis vectors
		//B1=(P1-P0), B2=(P2-P0).
		point = sub(myRay.pos, P0);
		point_B1 = dot(point,B1unitV);
		point_B2 = dot(point,B2unitV);
		B1_B2    = dot(B1unitV,B2unitV);		
		m = (point_B1-(point_B2*B1_B2))/(1-(B1_B2*B1_B2)); //Basis 1 length
		n = point_B2-(m*B1_B2); //Basis 2 length
		m = m/B1mag; // was using unit length basis vectors to make math easier
		n = n/B2mag; // convert back to regular size vector
		
		if ( m >= 0.0 && m <= 1.0 && n >= 0.0 && n <= 1.0 ) {
			//in crystal
			double MagG, Magkp, MagkG, *d_rand, lambda1, lambda2, t2, absorptionLength;
			Vector kp, u, Gprime, kG, kGunitV, k1prime, k2prime, k1, k2;


			// TODO: Because this step is generally repeated, it might be worth it to abstract to a helper function
			// t2 is masquerading as a length don't be fooled XD
			// 	NOTE: I am using standard notation from calculus, where t1 is the intersection point of the first plane using
			// 		parametric equations of a 3D line and t2 is the intersection with the back plane. In this case, because the
			// 		the point is already at t1, t2 is, therefore, the distance from P1 to P2.
			t2 = (dot(Normal, sub(P0_back, myRay.pos))/dot(Normal, myRay.v));
			// Determines points of intersection in plane. Currently not needed, but leaving here in perpetuity
			// PIntersection = add(mult(myRay.v, t2), myRay.pos);
			absorptionLength = lengthFromProbability(t2, myRay.w);
			// Update the ray path length and position
			myRay.pos = add(mult(myRay.v, absorptionLength), myRay.pos);
			myRay.l += absorptionLength;

			Magkp = 2*PI/myRay.w;
			kp = mult(myRay.v, Magkp);
			MagG = (2*PI*sqrt(pow(mh,2)+pow(mk,2)+pow(ml,2))) / latticeConstant;

			// TODO: Figure out how the rocking curve works and implement with new angles
			u = unit(sub(P1,P0));
			d_rand =  rand_double(R_DOUBLE,4);
			double drock_radian = sigmarock*PI/180;
			double cos_alpha = cos(PI*d_rand[0]);
			double sin_alpha = sin(PI*d_rand[0]);
			double gr = gauss_rand();
			double cos_beta = cos(drock_radian*gr);
			double sin_beta = sin(drock_radian*gr);
			Gprime.x = cos_beta*UG.x + sin_beta*cos_alpha*(u.x*UG.z-u.z*UG.y) + sin_beta*sin_alpha*u.x;
			Gprime.y = cos_beta*UG.y + sin_beta*cos_alpha*(u.z*UG.x-u.x*UG.z) + sin_beta*sin_alpha*u.y;
			Gprime.z = cos_beta*UG.z + sin_beta*cos_alpha*(u.x*UG.y-u.y*UG.x) + sin_beta*sin_alpha*u.z;
			Gprime = mult(Gprime, MagG);
			kG = add(kp,Gprime);
			MagkG = magnitude(kG);

			double a = MagkG/Magkp;

			// Outside of SPDC condition
			if ( MagkG > Magkp ) {			
				myRay.i = 1.0;
				write_ray(out, myRay);
			// Generate SPDC photon pairs
			} else {
				Ray myRay1, myRay2;

				// Here we need to rotate k1 and k2 in the prime system about the z-axis randomly by 2Pi
				double cos_theta = cos(2*PI*d_rand[1]); 
				double sin_theta = sin(2*PI*d_rand[1]);
				
				double xr = d_rand[2];
				if (CS_Method == Complete){
					double xr_min = (1+a)*(cos(minAlphaS)-1)/2/(a*cos(minAlphaS)-1);
					double xr_max = (1+a)*(cos(maxAlphaS)-1)/2/(a*cos(maxAlphaS)-1);
					xr  = (xr_max - xr_min)*xr + xr_min;
				}
				
				maxAlphaS = fmin(maxAlphaS, PI);
				minAlphaS = Calc_AlphaS_Min(maxAlphaS, a);
				double AlphaS = Newton_Raphson(xr, a, minAlphaS, maxAlphaS, Eps, nIter, CS_Method);
				double AlphaI = as2ai(AlphaS, a);

				fprintf(Alpha_file,"%le, %le, %le\n",AlphaS, AlphaI, AlphaS+AlphaI);
				
				double h = MagkG*sin(AlphaI)*sin(AlphaS)/sin(AlphaS+AlphaI);

				k1prime.x = - sin_theta * h;
   				k1prime.y =   cos_theta * h;
				k1prime.z = MagkG*sin(AlphaI)*cos(AlphaS)/sin(AlphaS+AlphaI);
					
				k2prime.x = - sin_theta * (-h);
				k2prime.y =   cos_theta * (-h);
				k2prime.z = MagkG*sin(AlphaS)*cos(AlphaI)/sin(AlphaS+AlphaI);

				// return rotated k1 and k2 vectors using transpose of R matrix
				
				kGunitV = unit(kG);					

				k1.x = (pow(kGunitV.y,2)+pow(kGunitV.x,2)*kGunitV.z) /(pow(kGunitV.x,2)+pow(kGunitV.y,2))*k1prime.x + (kGunitV.x*kGunitV.y*(-1+kGunitV.z))/(pow(kGunitV.x,2)+pow(kGunitV.y,2))*k1prime.y + kGunitV.x*k1prime.z;
				k1.y = (kGunitV.x*kGunitV.y*(-1+kGunitV.z))/(pow(kGunitV.x,2)+pow(kGunitV.y,2))*k1prime.x + (pow(kGunitV.x,2)+pow(kGunitV.y,2)*kGunitV.z) /(pow(kGunitV.x,2)+pow(kGunitV.y,2))*k1prime.y + kGunitV.y*k1prime.z;
				k1.z = - kGunitV.x*k1prime.x - kGunitV.y*k1prime.y + kGunitV.z*k1prime.z;
				
				k2.x = (pow(kGunitV.y,2)+pow(kGunitV.x,2)*kGunitV.z) /(pow(kGunitV.x,2)+pow(kGunitV.y,2))*k2prime.x + (kGunitV.x*kGunitV.y*(-1+kGunitV.z))/(pow(kGunitV.x,2)+pow(kGunitV.y,2))*k2prime.y + kGunitV.x*k2prime.z;
				k2.y = (kGunitV.x*kGunitV.y*(-1+kGunitV.z))/(pow(kGunitV.x,2)+pow(kGunitV.y,2))*k2prime.x + (pow(kGunitV.x,2)+pow(kGunitV.y,2)*kGunitV.z) /(pow(kGunitV.x,2)+pow(kGunitV.y,2))*k2prime.y + kGunitV.y*k2prime.z;
				k2.z = - kGunitV.x*k2prime.x - kGunitV.y*k2prime.y + kGunitV.z*k2prime.z;

					
				lambda1 = 2*PI/magnitude(k1);
				lambda2 = 2*PI/magnitude(k2);
				
				k1 = unit(k1);
				k2 = unit(k2);

				myRay1 = myRay;
 				myRay1.v.x = k1.x;
				myRay1.v.y = k1.y;
				myRay1.v.z = k1.z;
				myRay1.w = lambda1;

				myRay2 = myRay;
				myRay2.v.x = k2.x;
				myRay2.v.y = k2.y;
				myRay2.v.z = k2.z;
				myRay2.ray = myRay.ray + 1;
				myRay2.w = lambda2;

				// TODO: Add a check to see if it exits through the surface of the material or through the 
				// 		the sides. :)
				double t3, t4, *pAtt;
				t3 = (dot(Normal, sub(P0, myRay1.pos))/dot(Normal, myRay1.v));
				t4 = (dot(Normal, sub(P0, myRay2.pos))/dot(Normal, myRay2.v));

				pAtt = rand_double(R_DOUBLE, 2);

				myRay1.i = (pAtt[0] < probabilityFromLength(t3, myRay1.w)) ? 0.0 : 1.0;
				myRay2.i = (pAtt[1] < probabilityFromLength(t4, myRay2.w)) ? 0.0 : 1.0;

				write_ray(out, myRay1);
				write_ray(out, myRay2);
			}
	
            } else {
				myRay.i = 0.0; // ray is outside crystal aperture
				write_ray(out, myRay);
		}
	}

	fclose(in);
	fclose(out);
	fclose(Alpha_file);
	
	rand_double(R_FREE,0);

	return 0;
}
