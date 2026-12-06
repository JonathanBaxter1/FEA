#include <stdio.h>

// Solve Matrix
void solveMatrix(float k[3][3], float f[3], float u[3])
{
	// F = KU

	size_t i;
	float divisor, scale;

	// Top row divide
	divisor = k[0][0];
	k[0][0] = 1.0f;
	for (i = 1; i < 3; i++) k[0][i] /= divisor;
	f[0] /= divisor;

	// Middle row zero
	scale = k[1][0];
	k[1][0] = 0.0f;
	for (i = 1; i < 3; i++) k[1][i] -= scale*k[0][i];
	f[1] -= scale*f[0];

	// Middle row divide
	divisor = k[1][1];
	k[1][1] = 1.0f;
	for (i = 2; i < 3; i++) k[1][i] /= divisor;
	f[1] /= divisor;

	// Final row zero 1
	scale = k[2][0];
	k[2][0] = 0.0f;
	for (i = 1; i < 3; i++) k[2][i] -= scale*k[0][i];
	f[2] -= scale*f[0];

	// Final row zero 2
	scale = k[2][1];
	k[2][1] = 0.0f;
	for (i = 2; i < 3; i++) k[2][i] -= scale*k[1][i];
	f[2] -= scale*f[1];

	// Final row divide
	divisor = k[2][2];
	k[2][2] = 1.0f;
//	for (i = 3; i < 3; i++) k[2][i] /= divisor;
	f[2] /= divisor;


	// ----------- second -------------

	// Middle row - final row
	scale = k[1][2];
//	k[1][2] = 0.0f;
	f[1] -= scale*f[2];

	// Top row - middle row
	scale = k[0][1];
//	k[0][1] = 0.0f;
	f[0] -= scale*f[1];

	// Top row - bottom row
	scale = k[0][2];
//	k[0][2] = 0.0f;
	f[0] -= scale*f[2];

	// Copy f to u
	for (i = 0; i < 3; i++) u[i] = f[i];
}

// Show Displacements
void printResults(float u[3])
{
	for (size_t i = 0; i < 3; i++) printf("%f\n", u[i]);
}

int main()
{
	// Set stiffness matrix and force vector
	float k[3][3] = {
		{2.0f, 3.0f, 4.0f},
		{5.0f, 6.0f, 7.0f},
		{8.0f, 4.0f, 2.0f},
	};
	float f[3] = {1.0f, 2.0f, 3.0f};
	float u[3];

	// Solve
	solveMatrix(k, f, u);

	// Show Results
	printResults(u);

	return 0;
}
