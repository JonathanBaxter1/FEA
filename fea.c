#include <stdio.h>
#include <stddef.h>
#include <math.h>

#define NUM_NODES 4
#define NUM_FORCES 1
#define NUM_CONSTRAINTS 1
#define NUM_BARS 7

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
	double e[NUM_BARS]; // Young's modulus
	double a[NUM_BARS]; // Cross-sectional area
	size_t pos[NUM_BARS][2]; // Nodes
} Bars;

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

// Show Results
void printResults(double u[NUM_NODES], Bars *bars, double nodes[NUM_NODES])
{
	printf("Displacement:\n");
	for (size_t i = 0; i < NUM_NODES; i++) printf("Node %zu: %.4fmm\n", i, u[i]*1000.0);
	printf("\n\tStress:\t\tStrain:\n");
	for (size_t i = 0; i < NUM_BARS; i++) {
		double strain = (u[bars->pos[i][0]] - u[bars->pos[i][1]])/(nodes[bars->pos[i][0]] - nodes[bars->pos[i][1]]);
		double stress = bars->e[i]*strain;
		printf("Bar %zu:\t%.2fMPa  \t%.5f\n", i, stress/1e6, strain);
	}
}

// Convert forces at nodes to force vector
void setForces(Forces *forces, Constraints *constraints, double f[NUM_NODES])
{
	for (size_t i = 0; i < NUM_NODES; i++) f[i] = 0.0;
	for (size_t i = 0; i < NUM_FORCES; i++) f[forces->node[i]] = forces->value[i];
	for (size_t i = 0; i < NUM_CONSTRAINTS; i++) {
		if (constraints->type[i] == FIXED) f[constraints->node[i]] = 0.0;
	}
}

// Find the stiffness matrix from bar info
void setStiffnessMatrix(Bars *bars, Constraints *constraints, double nodes[NUM_NODES], double k[NUM_NODES][NUM_NODES])
{
	size_t i, j;

	// Set matrix to all zeros
	for (i = 0; i < NUM_NODES; i++) for (j = 0; j < NUM_NODES; j++) k[i][j] = 0.0;

	// Setup matrix
	for (i = 0; i < NUM_BARS; i++) {
		double length = fabs(nodes[bars->pos[i][0]] - nodes[bars->pos[i][1]]);
		double barK = bars->e[i]*bars->a[i]/length;
		k[bars->pos[i][0]][bars->pos[i][0]] += barK;
		k[bars->pos[i][0]][bars->pos[i][1]] += -barK;
		k[bars->pos[i][1]][bars->pos[i][0]] += -barK;
		k[bars->pos[i][1]][bars->pos[i][1]] += barK;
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
	double nodes[NUM_NODES] = {0.0, 0.1, 0.2, 0.3};
	Bars bars = {
		.pos = {
			{0, 1},
			{0, 1},
			{0, 1},
			{1, 2},
			{1, 2},
			{2, 3},
			{0, 3},
		},
		.a = {0.0001, 0.0001, 0.0001, 0.0002, 0.0002, 0.005, 0.000001},
		.e = {200e9, 200e9, 200e9, 200e9, 200e9, 200e9, 200e9}
	};
	Forces forces = {
		.value = {10000.0},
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
	setStiffnessMatrix(&bars, &constraints, nodes, k);

	// Solve
	solveMatrix(k, f);
	double *u = f;

	// Show Results
	printResults(u, &bars, nodes);

	return 0;
}
