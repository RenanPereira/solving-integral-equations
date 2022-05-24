//Renan Câmara Pereira 2022

#include <cmath>
#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <tuple>
#include <omp.h>
#include <algorithm>
#include <gsl/gsl_chebyshev.h>
#include "root_solver.h"
#include "integral.h"
#include "grid.h"
#include "solving_integral_equations.h"
#include "integral_equations_examples.h"

using namespace std;


class humano
{
public:
	double idade;
	double altura;
public:
	humano(){};
	humano(void* );

};

humano::humano(void* modelParams)
{
	idade = ((class humano *)(modelParams))->idade;
	altura = ((class humano *)(modelParams))->altura;
};



void teste(void *parameters)
{
	class humano exemplo(parameters);

	cout << exemplo.idade << "\t" << exemplo.altura << "\n";
}


int main(void)
{	

/*
	const int N = 15;
	vector<double> coeff(N, 1.0);
	coeff[4] = 1.0;
	ChebyshevPolynomialsFirstKind f(coeff);


	//START COUNTING TIME
    double start_s = omp_get_wtime();

	cout << f.evaluate(0.1) << "\n";

	//STOP CLOCK AND PRINT RUN TIME
    double stop_s = omp_get_wtime();
    double run_time = (stop_s-start_s);
    std::cout << "Run Time: " << run_time << std::endl;
*/


	//build integral equation with one function expansion
	IntegralEquationExampleParameters exampleParams;
	exampleParams.integrationPrecision = 1E-9;
	exampleParams.lowerIntegrationBound = 0.0;
	exampleParams.upperIntegrationBound = +1.0;
	IntegralEquationWithOneFunctionExpansion equationToSolve(&integralEquationExample6, &exampleParams);



	solveIntegralEquationWithOneFunctionParameters params;
	params.xMin = 0.0;
	params.xMax = +1.0;
	params.function = equationToSolve;


	const int dim = 10;
	vector<double> guesses(dim, 0.0);
	guesses[0] = 2.0;
	find_root(dim, 1E-7, &guesses[0], &params, &solveIntegralEquationWithOneFunctionNEW, 2);

	for (int i = 0; i < dim; ++i)
	{
		cout << guesses[i] << "\n";
	}
	cout << "\n";


	ChebyshevPolynomialsFirstKind f(guesses);

	int N = 20;
	OneDimensionalGrid grid(params.xMin, params.xMax, N);
	for (int i = 0; i < N; ++i)
	{	
		double x = grid.getGridPoint(i);
		cout << x << "\t" << equationToSolve.evaluate(x, guesses) << "\t" << f.evaluate(x) - integralEquationExample6ExactSolution(x) << "\n";
	}



	class humano renan;
	renan.idade = 22;
	renan.altura = 180;

	teste(&renan);



	return 0;
}



