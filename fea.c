#include <stdio.h>

#define MAT_SIZE 3

// Solve Matrix
void solveMatrix(float k[MAT_SIZE][MAT_SIZE], float f[MAT_SIZE], float u[MAT_SIZE])
{
	// F = KU

	size_t i, j, l;
	float divisor, scale;

	for (i = 0; i < MAT_SIZE; i++) {
		// Zero
		for (j = 0; j < i; j++) {
			scale = k[i][j];
			for (l = j + 1; l < MAT_SIZE; l++) k[i][l] -= scale*k[j][l];
			f[i] -= scale*f[j];
		}

		// Divide
		divisor = k[i][i];
		for (j = i + 1; j < MAT_SIZE; j++) k[i][j] /= divisor;
		f[i] /= divisor;
	}
	for (i = MAT_SIZE - 1; i-- > 0;) {
		for (j = i + 1; j < MAT_SIZE; j++) f[i] -= k[i][j]*f[j];
	}

	// Copy f to u
	for (i = 0; i < MAT_SIZE; i++) u[i] = f[i];
}

// Show Displacements
void printResults(float u[MAT_SIZE])
{
	for (size_t i = 0; i < MAT_SIZE; i++) printf("%f\n", u[i]);
}

int main()
{
	// Set stiffness matrix and force vector
	float k[MAT_SIZE][MAT_SIZE] = {
		{2.0f, 3.0f, 4.0f},
		{5.0f, 6.0f, 7.0f},
		{8.0f, 4.0f, 2.0f},
	};
	float f[MAT_SIZE] = {1.0f, 2.0f, 3.0f};
	float u[MAT_SIZE];

	// Solve
	solveMatrix(k, f, u);

	// Show Results
	printResults(u);

	return 0;
}
