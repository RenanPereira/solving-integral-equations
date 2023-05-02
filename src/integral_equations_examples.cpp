#include <cmath>
#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <gsl/gsl_chebyshev.h>
#include "integral.h"
#include "series_expansion.h"
#include "solving_integral_equations.h"
#include "integral_equations_examples.h"

using namespace std;


double integralEquationExample1CPFKIntegrand(double y, void *parameters)
{   
	vector<double> c = ((struct IntegralEquationExampleParameters *)(parameters))->coefficients;
	double x = ((struct IntegralEquationExampleParameters *)(parameters))->externalVariable;

	ChebyshevPolynomialsFirstKind f(c);
	double fy = f.evaluate(y);

    double integrand = x*y*pow(fy,2);

    return integrand;
}

double integralEquationExample1CPFK(double x, vector<double> &coeff, void * parameters)
{	
	double precision = ((struct IntegralEquationExampleParameters *)(parameters))->integrationPrecision;
	double xMin = ((struct IntegralEquationExampleParameters *)(parameters))->lowerIntegrationBound;
	double xMax = ((struct IntegralEquationExampleParameters *)(parameters))->upperIntegrationBound;

	IntegralEquationExampleParameters params;
	params.coefficients = coeff;
	params.externalVariable = x;
    double integral = integrate_QAGS_PRO("integralEquationExample1", xMin, xMax, &params, &integralEquationExample1CPFKIntegrand, 2000, precision, precision);

    ChebyshevPolynomialsFirstKind f(coeff);

	double equation = f.evaluate(x) - ( 1.0 - 5.0*x/12.0 + integral );

	return equation;
}


double integralEquationExample2CPFKIntegrand(double y, void *parameters)
{   
	vector<double> c = ((struct IntegralEquationExampleParameters *)(parameters))->coefficients;
	//double x = ((struct IntegralEquationExampleParameters *)(parameters))->externalVariable;

	ChebyshevPolynomialsFirstKind f(c);
	double fy = f.evaluate(y);

    double integrand = ( 4*y + M_PI*sin(M_PI*y) )/( pow(fy,2) + pow(y,2) + 1.0 );

    return integrand;
}

double integralEquationExample2CPFK(double x, vector<double> &coeff, void * parameters)
{	
	double precision = ((struct IntegralEquationExampleParameters *)(parameters))->integrationPrecision;
	double xMin = ((struct IntegralEquationExampleParameters *)(parameters))->lowerIntegrationBound;
	double xMax = ((struct IntegralEquationExampleParameters *)(parameters))->upperIntegrationBound;

	IntegralEquationExampleParameters params;
	params.coefficients = coeff;
	params.externalVariable = x;
    double integral = integrate_QAGS_PRO("integralEquationExample2", xMin, xMax, &params, &integralEquationExample2CPFKIntegrand, 2000, precision, precision);

    ChebyshevPolynomialsFirstKind f(coeff);

	double equation = f.evaluate(x) - ( x*integral - 2*x*log(3) + sin(0.5*M_PI*x) );

	return equation;
}


double integralEquationExample3CPFKIntegrand(double y, void *parameters)
{   
	vector<double> c = ((struct IntegralEquationExampleParameters *)(parameters))->coefficients;
	//double x = ((struct IntegralEquationExampleParameters *)(parameters))->externalVariable;

	ChebyshevPolynomialsFirstKind f(c);
	double fy = f.evaluate(y);

    double integrand = y*sqrt(fy);

    return integrand;
}

double integralEquationExample3CPFK(double x, vector<double> &coeff, void * parameters)
{	
	double precision = ((struct IntegralEquationExampleParameters *)(parameters))->integrationPrecision;
	double xMin = ((struct IntegralEquationExampleParameters *)(parameters))->lowerIntegrationBound;
	double xMax = ((struct IntegralEquationExampleParameters *)(parameters))->upperIntegrationBound;

	IntegralEquationExampleParameters params;
	params.coefficients = coeff;
	params.externalVariable = x;
    double integral = integrate_QAGS_PRO("integralEquationExample3", xMin, xMax, &params, &integralEquationExample3CPFKIntegrand, 2000, precision, precision);

    ChebyshevPolynomialsFirstKind f(coeff);

	double equation = f.evaluate(x) - ( x*integral + 2.0 - (2*sqrt(2)-1)*x/3.0 - pow(x,2) );

	return equation;
}


double integralEquationExample4CPFKIntegrand(double y, void *parameters)
{   
	vector<double> c = ((struct IntegralEquationExampleParameters *)(parameters))->coefficients;
	double x = ((struct IntegralEquationExampleParameters *)(parameters))->externalVariable;

	ChebyshevPolynomialsFirstKind f(c);
	double fy = f.evaluate(y);

    double integrand = (x+y)*exp(fy);

    return integrand;
}

double integralEquationExample4CPFK(double x, vector<double> &coeff, void * parameters)
{	
	double precision = ((struct IntegralEquationExampleParameters *)(parameters))->integrationPrecision;
	double xMin = ((struct IntegralEquationExampleParameters *)(parameters))->lowerIntegrationBound;
	double xMax = ((struct IntegralEquationExampleParameters *)(parameters))->upperIntegrationBound;

	IntegralEquationExampleParameters params;
	params.coefficients = coeff;
	params.externalVariable = x;
    double integral = integrate_QAGS_PRO("integralEquationExample4", xMin, xMax, &params, &integralEquationExample4CPFKIntegrand, 2000, precision, precision);

    ChebyshevPolynomialsFirstKind f(coeff);

	double equation = f.evaluate(x) - ( 1 + x*exp(1) - integral );

	return equation;
}


double integralEquationExample5CPFKIntegrand(double y, void *parameters)
{   
	vector<double> c = ((struct IntegralEquationExampleParameters *)(parameters))->coefficients;
	double x = ((struct IntegralEquationExampleParameters *)(parameters))->externalVariable;

	ChebyshevPolynomialsFirstKind f(c);
	double fy = f.evaluate(y);

    double integrand = exp(x-2*y)*pow(fy,3);

    return integrand;
}

double integralEquationExample5CPFK(double x, vector<double> &coeff, void * parameters)
{	
	double precision = ((struct IntegralEquationExampleParameters *)(parameters))->integrationPrecision;
	double xMin = ((struct IntegralEquationExampleParameters *)(parameters))->lowerIntegrationBound;
	double xMax = ((struct IntegralEquationExampleParameters *)(parameters))->upperIntegrationBound;

	IntegralEquationExampleParameters params;
	params.coefficients = coeff;
	params.externalVariable = x;
    double integral = integrate_QAGS_PRO("integralEquationExample5", xMin, xMax, &params, &integralEquationExample5CPFKIntegrand, 2000, precision, precision);

    ChebyshevPolynomialsFirstKind f(coeff);

	double equation = f.evaluate(x) - ( exp(x+1) - integral );

	return equation;
}


double integralEquationExample6CPFKIntegrand(double y, void *parameters)
{   
	vector<double> c = ((struct IntegralEquationExampleParameters *)(parameters))->coefficients;
	double x = ((struct IntegralEquationExampleParameters *)(parameters))->externalVariable;

	ChebyshevPolynomialsFirstKind f(c);
	double fy = f.evaluate(y);

    double integrand = cos(M_PI*x)*sin(M_PI*y)*pow(fy,3);

    return integrand;
}
double integralEquationExample6CPFK(double x, vector<double> &coeff, void * parameters)
{	
	double precision = ((struct IntegralEquationExampleParameters *)(parameters))->integrationPrecision;
	double xMin = ((struct IntegralEquationExampleParameters *)(parameters))->lowerIntegrationBound;
	double xMax = ((struct IntegralEquationExampleParameters *)(parameters))->upperIntegrationBound;

	IntegralEquationExampleParameters params;
	params.coefficients = coeff;
	params.externalVariable = x;
    double integral = integrate_QAGS_PRO("integralEquationExample6", xMin, xMax, &params, &integralEquationExample6CPFKIntegrand, 2000, precision, precision);

    ChebyshevPolynomialsFirstKind f(coeff);

	double equation = f.evaluate(x) - ( (1./5.)*integral + sin(M_PI*x) );

	return equation;
}


double integralEquationExample7CPFKIntegrand(double y, void *parameters)
{   
	vector<double> c = ((struct IntegralEquationExampleParameters *)(parameters))->coefficients;
	double x = ((struct IntegralEquationExampleParameters *)(parameters))->externalVariable;

	ChebyshevPolynomialsFirstKind f(c);
	double fy = f.evaluate(y);

    double integrand = (x+1)*exp(-x*y)*fy;

    return integrand;
}
double integralEquationExample7CPFK(double x, vector<double> &coeff, void * parameters)
{	
	double precision = ((struct IntegralEquationExampleParameters *)(parameters))->integrationPrecision;
	double xMin = ((struct IntegralEquationExampleParameters *)(parameters))->lowerIntegrationBound;
	double xMax = ((struct IntegralEquationExampleParameters *)(parameters))->upperIntegrationBound;

	IntegralEquationExampleParameters params;
	params.coefficients = coeff;
	params.externalVariable = x;
    double integral = integrate_QAGS_PRO("integralEquationExample7", xMin, xMax, &params, &integralEquationExample7CPFKIntegrand, 2000, precision, precision);

    ChebyshevPolynomialsFirstKind f(coeff);

	double equation = f.evaluate(x) - ( exp(-x) - 0.5 + 0.5*exp(-x-1) + 0.5*integral );

	return equation;
}


double integralEquationExample8CPFKIntegrand(double y, void *parameters)
{   
	vector<double> c = ((struct IntegralEquationExampleParameters *)(parameters))->coefficients;
	double x = ((struct IntegralEquationExampleParameters *)(parameters))->externalVariable;

	ChebyshevPolynomialsFirstKind f(c);
	double fy = f.evaluate(y);

    double integrand = ( 1.0/( 1.0 + pow(x-y,2) ) )*fy;

    return integrand;
}

double integralEquationExample8CPFK(double x, vector<double> &coeff, void * parameters)
{	
	double precision = ((struct IntegralEquationExampleParameters *)(parameters))->integrationPrecision;
	double xMin = ((struct IntegralEquationExampleParameters *)(parameters))->lowerIntegrationBound;
	double xMax = ((struct IntegralEquationExampleParameters *)(parameters))->upperIntegrationBound;

	IntegralEquationExampleParameters params;
	params.coefficients = coeff;
	params.externalVariable = x;
    double integral = integrate_QAGS_PRO("integralEquationExample8", xMin, xMax, &params, &integralEquationExample8CPFKIntegrand, 2000, precision, precision);

    ChebyshevPolynomialsFirstKind f(coeff);

	double equation = f.evaluate(x) + ( 1.0/M_PI )*integral - 1.0;

	return equation;
}


////////////////////////////////////////////////////////////////////////////////////////////////////////////


double integralEquationExample1ExactSolution(double x)
{
	double solution = 1.0 + x/3.0;

	return solution;
}

double integralEquationExample2ExactSolution(double x)
{
	double solution = sin(0.5*M_PI*x);

	return solution;
}

double integralEquationExample3ExactSolution(double x)
{
	double solution = 2.0 - pow(x,2);

	return solution;
}

double integralEquationExample4ExactSolution(double x)
{
	double solution = x;

	return solution;
}

double integralEquationExample5ExactSolution(double x)
{
	double solution = exp(x);

	return solution;
}

double integralEquationExample6ExactSolution(double x)
{
	double solution = sin(M_PI*x) + ( (1.0/3.0)*(20.0-sqrt(391)) )*cos(M_PI*x);

	return solution;
}


////////////////////////////////////////////////////////////////////////////////////////////////////////////


double integralEquationExample1SEIntegrand(double y, void *parameters)
{   
	SeriesExpansion1D *function = ((struct IntegralEquationExampleSEParameters *)(parameters))->functionSeries;
	double x = ((struct IntegralEquationExampleSEParameters *)(parameters))->externalVariable;

	double fy = function->evaluate(y);

    double integrand = x*y*pow(fy,2);

    return integrand;
}

double integralEquationExample1SE(double x, SeriesExpansion1D& function, void * parameters)
{	
	double precision = ((struct IntegralEquationExampleSEParameters *)(parameters))->integrationPrecision;
	double xMin = ((struct IntegralEquationExampleSEParameters *)(parameters))->lowerIntegrationBound;
	double xMax = ((struct IntegralEquationExampleSEParameters *)(parameters))->upperIntegrationBound;

	IntegralEquationExampleSEParameters params;
	params.functionSeries = &function;
	params.externalVariable = x;
    double integral = integrate_QAGS_PRO("integralEquationExample1", xMin, xMax, &params, &integralEquationExample1SEIntegrand, 2000, precision, precision);

    double fx = function.evaluate(x);

	double equation = fx - ( 1.0 - 5.0*x/12.0 + integral );

	return equation;
}



double integralEquationExample2SEIntegrand(double y, void *parameters)
{   
	SeriesExpansion1D *function = ((struct IntegralEquationExampleSEParameters *)(parameters))->functionSeries;
	//double x = ((struct IntegralEquationExampleSEParameters *)(parameters))->externalVariable;

	double fy = function->evaluate(y);

    double integrand = ( 4*y + M_PI*sin(M_PI*y) )/( pow(fy,2) + pow(y,2) + 1.0 );

    return integrand;
}

double integralEquationExample2SE(double x, SeriesExpansion1D& function, void * parameters)
{	
	double precision = ((struct IntegralEquationExampleSEParameters *)(parameters))->integrationPrecision;
	double xMin = ((struct IntegralEquationExampleSEParameters *)(parameters))->lowerIntegrationBound;
	double xMax = ((struct IntegralEquationExampleSEParameters *)(parameters))->upperIntegrationBound;

	IntegralEquationExampleSEParameters params;
	params.functionSeries = &function;
	params.externalVariable = x;
    double integral = integrate_QAGS_PRO("integralEquationExample2", xMin, xMax, &params, &integralEquationExample2SEIntegrand, 2000, precision, precision);

    double fx = function.evaluate(x);

	double equation = fx - ( x*integral - 2*x*log(3) + sin(0.5*M_PI*x) );

	return equation;
}