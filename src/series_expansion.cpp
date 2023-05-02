#include <cmath>
#include <vector>
#include <iostream>
#include "series_expansion.h"

using namespace std;


double SeriesExpansion1D::getCoefficient(const int i)
{ 
	if( i<0 || i>=getOrder() ){ cout << "Index is outside the range\n"; abort(); }
	return coefficients[i]; 
};

double SeriesExpansion1D::evaluate(double x)
{	
	cout << "Using evaluate from SeriesExpansion1D! Such is not defined!\n";
	abort();
	return x*0;
}


////////////////////////////////////////////////////////////////////////////////////////////////////////////


double ChebyshevPolynomialsFirstKind::RecursionRelation(const int n, const double x)
{	
	double T = 0.0;

	if ( n==0 )
	{ 
		T = 1.0; 
	}
	else
	{
		if ( n==1 )
		{ 
			T = x; 
		}
		else{        
			T = 2*x*RecursionRelation(n-1, x) - RecursionRelation(n-2, x); 
		}
	}

	return T;
}

double ChebyshevPolynomialsFirstKind::ClenshawAlgorithm(const int j, const double x)
{	
	const int n = getOrder();
	double y = 0.0;

	if ( j==n+1 || j==n )
	{
		y = 0.0;
	}
	else
	{
		if ( j>=1 && j<=n-1)
		{
			y = 2*x*ClenshawAlgorithm(j+1, x) - ClenshawAlgorithm(j+2, x) + getCoefficient(j); 
		}
		else
		{
			y = x*ClenshawAlgorithm(1, x) - ClenshawAlgorithm(2, x) + 0.5*getCoefficient(0); 
		}
	}

	return y;
}

double ChebyshevPolynomialsFirstKind::evaluateByDefinition(double x)
{	
	double f = -0.5*getCoefficient(0);
	for (int i = 0; i < getOrder(); ++i)
	{
		f = f + getCoefficient(i)*RecursionRelation(i, x);
	}

	return f;
}

double ChebyshevPolynomialsFirstKind::evaluate(double x)
{	
	double f = ClenshawAlgorithm(0, x);

	return f;
}


////////////////////////////////////////////////////////////////////////////////////////////////////////////


double Taylor::evaluate(double x)
{	
	double sum = 0.0;
	for (int i = 0; i < getOrder(); ++i)
	{
		sum = sum + getCoefficient(i)*pow(x,i);
	}

	return sum;
}


////////////////////////////////////////////////////////////////////////////////////////////////////////////


void PadeApproximant::setCoefficients(vector<double> &coefficientsAux, int denominatorOrderAux)
{  
	SeriesExpansion1D::setCoefficients(coefficientsAux); 

	if ( denominatorOrderAux>getOrder() || denominatorOrderAux<0 )
	{
		cout << "PadeApproximant: Choosen order for the denominator sum is larger than the size of the coefficients or it is negative!\n"; abort();
	}
	else
	{
		denominatorOrder = denominatorOrderAux; 
		numeratorOrder = getOrder() - denominatorOrder;
	}
};

double PadeApproximant::evaluate(double x)
{	
	double numeratorSum = 0.0;
	for (int i = 0; i < numeratorOrder; ++i)
	{
		numeratorSum = numeratorSum + getCoefficient(i)*pow(x,i);
	}

	double denominatorSum = 0.0;
	for (int i = 0; i < denominatorOrder; ++i)
	{
		denominatorSum = denominatorSum + getCoefficient(numeratorOrder+i)*pow(x,i+1);
	}

	double sum = numeratorSum/( 1.0 + denominatorSum );

	return sum;
}






