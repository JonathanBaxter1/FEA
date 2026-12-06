#include <stdio.h>
#include <stdlib.h>

#define NUM_NODES 4
#define NUM_FORCES 1
#define NUM_CONSTRAINTS 1
#define NUM_SPRINGS 5

// Types
enum ConstraintType {
	FIXED
};
typedef struct {
	enum ConstraintType type[NUM_CONSTRAINTS];
	size_t node[NUM_CONSTRAINTS];
} Constraints;
typedef struct {
	double value[NUM_FORCES];
	size_t node[NUM_FORCES];
} Forces;
typedef struct {
	double k[NUM_SPRINGS];
	size_t pos[NUM_SPRINGS][2];
} Springs;

// Solve Matrix
void solveMatrix(double a[NUM_NODES][NUM_NODES], double b[NUM_NODES])
{
	size_t i, j, l;
	double divisor, scale;

	for (i = 0; i < NUM_NODES; i++) {
		// Zero
		for (j = 0; j < i; j++) {
			scale = a[i][j];
			for (l = j + 1; l < NUM_NODES; l++) a[i][l] -= scale*a[j][l];
			b[i] -= scale*b[j];
		}

		// Divide
		divisor = a[i][i];
		for (j = i + 1; j < NUM_NODES; j++) a[i][j] /= divisor;
		b[i] /= divisor;
	}
	for (i = NUM_NODES - 1; i-- > 0;) {
		for (j = i + 1; j < NUM_NODES; j++) b[i] -= a[i][j]*b[j];
	}
}

// Show Displacements
void printResults(double u[NUM_NODES])
{
	for (size_t i = 0; i < NUM_NODES; i++) printf("%f\n", u[i]);
}

// Convert forces at nodes to force vector
void setForces(Forces *forces, Constraints *constraints, double f[NUM_NODES])
{
	for (size_t i = 0; i < NUM_NODES; i++) f[i] = 0.0f;
	for (size_t i = 0; i < NUM_FORCES; i++) f[forces->node[i]] = forces->value[i];
	for (size_t i = 0; i < NUM_CONSTRAINTS; i++) {
		if (constraints->type[i] == FIXED) f[constraints->node[i]] = 0.0f;
	}
}

// Find the stiffness matrix from spring positions/stiffnesses
void setStiffnessMatrix(Springs *springs, Constraints *constraints, double k[NUM_NODES][NUM_NODES])
{
	size_t i, j;

	// Set matrix to all zeros
	for (i = 0; i < NUM_NODES; i++) for (j = 0; j < NUM_NODES; j++) k[i][j] = 0.0;

	// Setup matrix
	for (i = 0; i < NUM_SPRINGS; i++) {
		k[springs->pos[i][0]][springs->pos[i][0]] += springs->k[i];
		k[springs->pos[i][0]][springs->pos[i][1]] += -springs->k[i];
		k[springs->pos[i][1]][springs->pos[i][0]] += -springs->k[i];
		k[springs->pos[i][1]][springs->pos[i][1]] += springs->k[i];
	}

	// Add constraints
	for (i = 0; i < NUM_CONSTRAINTS; i++) {
		if (constraints->type[i] == FIXED) {
			for (j = 0; j < NUM_NODES; j++) {
				k[j][constraints->node[i]] = 0.0;
				k[constraints->node[i]][j] = 0.0;
			}
			k[constraints->node[i]][constraints->node[i]] = 1.0;
		}
	}
}

// Main
int main()
{
	// Setup values
	Springs springs = {
		.pos = {
			{0, 1},
			{1, 2},
			{1, 2},
			{1, 3},
			{2, 3}
		},
		.k = {100.0, 200.0, 300.0, 400.0, 500.0}
	};
	Forces forces = {
		.value = {10.0},
		.node = {3}
	};
	Constraints constraints = {
		.type = {FIXED},
		.node = {0}
	};

	// Set stiffness matrix and force vector
	double k[NUM_NODES][NUM_NODES];
	double f[NUM_NODES];
	setForces(&forces, &constraints, f);
	setStiffnessMatrix(&springs, &constraints, k);

	// Solve
	solveMatrix(k, f);
	double *u = f;

	// Show Results
	printResults(u);

	return 0;
}
