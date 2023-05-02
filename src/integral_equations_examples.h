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


double integralEquationExample1CPFKIntegrand(double , void *);

double integralEquationExample1CPFK(double , vector<double> &, void * );


double integralEquationExample2CPFKIntegrand(double , void *);

double integralEquationExample2CPFK(double , vector<double> &, void * );


double integralEquationExample3CPFKIntegrand(double , void *);

double integralEquationExample3CPFK(double , vector<double> &, void * );


double integralEquationExample4CPFKIntegrand(double , void *);

double integralEquationExample4CPFK(double , vector<double> &, void * );


double integralEquationExample5CPFKIntegrand(double , void *);

double integralEquationExample5CPFK(double , vector<double> &, void * );


double integralEquationExample6CPFKIntegrand(double , void *);

double integralEquationExample6CPFK(double , vector<double> &, void * );


double integralEquationExample7CPFKIntegrand(double , void *);

double integralEquationExample7CPFK(double , vector<double> &, void * );


double integralEquationExample8CPFKIntegrand(double , void *);

double integralEquationExample8CPFK(double , vector<double> &, void * );


////////////////////////////////////////////////////////////////////////////////////////////////////////////


double integralEquationExample1ExactSolution(double );

double integralEquationExample2ExactSolution(double );

double integralEquationExample3ExactSolution(double );

double integralEquationExample4ExactSolution(double );

double integralEquationExample5ExactSolution(double );

double integralEquationExample6ExactSolution(double );


////////////////////////////////////////////////////////////////////////////////////////////////////////////


struct IntegralEquationExampleSEParameters
{	
	double integrationPrecision;
	double lowerIntegrationBound;
	double upperIntegrationBound;

	SeriesExpansion1D *functionSeries;
	double externalVariable;
};

double integralEquationExample1SEIntegrand(double , void *);

double integralEquationExample1SE(double , SeriesExpansion1D& , void * );


double integralEquationExample2SEIntegrand(double , void *);

double integralEquationExample2SE(double , SeriesExpansion1D& , void * );


#endif