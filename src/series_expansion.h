#ifndef SERIES_EXPANSION_H
#define SERIES_EXPANSION_H

using namespace std;


class SeriesExpansion1D
{
private:
	vector<double> coefficients;
	int order;

public:
	virtual void setCoefficients(vector<double> &coefficientsAux){ coefficients = coefficientsAux; order = coefficients.size(); };
	vector<double> getCoefficients(){ return coefficients; };
	double getCoefficient(const int );
	int getOrder(){ return order; };
	virtual double evaluate(double );
};


////////////////////////////////////////////////////////////////////////////////////////////////////////////


class ChebyshevPolynomialsFirstKind : public SeriesExpansion1D
{
private:

public:
	double RecursionRelation(const int , const double );
	double ClenshawAlgorithm(const int , const double );
	ChebyshevPolynomialsFirstKind(vector<double> &coefficientsAux){ setCoefficients(coefficientsAux); };
	double evaluateByDefinition(double );
	double evaluate(double ) override;
};


////////////////////////////////////////////////////////////////////////////////////////////////////////////


class Taylor : public SeriesExpansion1D
{
private:

public:
	Taylor(vector<double> &coefficientsAux){ setCoefficients(coefficientsAux); };
	double evaluate(double ) override;
};


////////////////////////////////////////////////////////////////////////////////////////////////////////////


class PadeApproximant : public SeriesExpansion1D
{
private:
	int denominatorOrder;
	int numeratorOrder;

public:
	void setCoefficients(vector<double> &, int );
	int getDenominatorOrder(){ return denominatorOrder; };
	int getNumeratorOrder(){ return numeratorOrder; };
	PadeApproximant(vector<double> &coefficientsAux, int denominatorOrderAux){ setCoefficients(coefficientsAux, denominatorOrderAux); };
	double evaluate(double ) override;
};



#endif