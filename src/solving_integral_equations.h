#ifndef SOLVING_INTEGRAL_EQUATIONS_H
#define SOLVING_INTEGRAL_EQUATIONS_H

#include <gsl/gsl_vector.h>

using namespace std;

int gsl_vector_size(const gsl_vector * );


////////////////////////////////////////////////////////////////////////////////////////////////////////////


class IntegralEquationWithOneFunctionExpansion
{
private:
	double (* function)(double, vector<double> &, void * );
	void * parameters;

public:
	IntegralEquationWithOneFunctionExpansion(){};
	IntegralEquationWithOneFunctionExpansion(void* );
	IntegralEquationWithOneFunctionExpansion(double (* functionAux)(double, vector<double> &, void * ), void * parametersAux){ function = functionAux; parameters = parametersAux; }
	void setFunction(double (* functionAux)(double, vector<double> &, void * )){ function = functionAux; };
	void setParameters(void * parametersAux){ parameters = parametersAux; };
	double evaluate(double x, vector<double> &coeffAux){ return function(x, coeffAux, parameters); }
};

struct solveIntegralEquationWithOneFunctionParameters
{	
	double xMin;
	double xMax;
	IntegralEquationWithOneFunctionExpansion integralEquation;
};

int solveIntegralEquationWithOneFunction(const gsl_vector *, void *, gsl_vector *);


////////////////////////////////////////////////////////////////////////////////////////////////////////////


class IntegralEquationWith1SeriesExpansion1D
{
private:
	double (* function)(double , SeriesExpansion1D& , void * );
	void * parameters;

public:
	IntegralEquationWith1SeriesExpansion1D(){};
	IntegralEquationWith1SeriesExpansion1D(double (* functionAux)(double, SeriesExpansion1D& , void * ), void * parametersAux){ function = functionAux; parameters = parametersAux; }
	double evaluate(double x, SeriesExpansion1D& series){ return function(x, series, parameters); }
};

struct solveIntegralEquationWith1SeriesExpansion1DParameters
{	
	int seriesDimension;
	double xMin;
	double xMax;
	IntegralEquationWith1SeriesExpansion1D integralEquation;
};

int solveIntegralEquationWith1SeriesExpansion1D(const gsl_vector *, void *, gsl_vector *);


#endif
