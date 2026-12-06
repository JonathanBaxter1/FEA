#include <stdio.h>

#define MAT_SIZE 3

// Solve Matrix
void solveMatrix(float a[MAT_SIZE][MAT_SIZE], float b[MAT_SIZE])
{
	size_t i, j, l;
	float divisor, scale;

	for (i = 0; i < MAT_SIZE; i++) {
		// Zero
		for (j = 0; j < i; j++) {
			scale = a[i][j];
			for (l = j + 1; l < MAT_SIZE; l++) a[i][l] -= scale*a[j][l];
			b[i] -= scale*b[j];
		}

		// Divide
		divisor = a[i][i];
		for (j = i + 1; j < MAT_SIZE; j++) a[i][j] /= divisor;
		b[i] /= divisor;
	}
	for (i = MAT_SIZE - 1; i-- > 0;) {
		for (j = i + 1; j < MAT_SIZE; j++) b[i] -= a[i][j]*b[j];
	}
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

	// Solve
	solveMatrix(k, f);

	// Show Results
	float *u = f;
	printResults(u);

	return 0;
}
