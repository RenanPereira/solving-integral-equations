#ifndef INTEGRAL_EQUATIONS_EXAMPLES_H
#define INTEGRAL_EQUATIONS_EXAMPLES_H

using namespace std;

struct IntegralEquationExampleParameters
{	
	double integrationPrecision;
	double lowerIntegrationBound;
	double upperIntegrationBound;

	vector<double> coefficients;
	double externalVariable;
};


double integralEquationExample1Integrand(double , void *);

double integralEquationExample1(double , vector<double> &, void * );

double integralEquationExample1ExactSolution(double );


double integralEquationExample2Integrand(double , void *);

double integralEquationExample2(double , vector<double> &, void * );

double integralEquationExample2ExactSolution(double );


double integralEquationExample3Integrand(double , void *);

double integralEquationExample3(double , vector<double> &, void * );

double integralEquationExample3ExactSolution(double );


double integralEquationExample4Integrand(double , void *);

double integralEquationExample4(double , vector<double> &, void * );

double integralEquationExample4ExactSolution(double );


double integralEquationExample5Integrand(double , void *);

double integralEquationExample5(double , vector<double> &, void * );

double integralEquationExample5ExactSolution(double );


double integralEquationExample6Integrand(double , void *);

double integralEquationExample6(double , vector<double> &, void * );

double integralEquationExample6ExactSolution(double );


double integralEquationExample7Integrand(double , void *);

double integralEquationExample7(double , vector<double> &, void * );


double integralEquationExample8Integrand(double , void *);

double integralEquationExample8(double , vector<double> &, void * );


#endif