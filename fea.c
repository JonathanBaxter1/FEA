#include <stdio.h>
#include <stdlib.h>
#include <math.h>

// Types
enum ConstraintType {
	FIXED
};
typedef struct {
	double *dis;
	size_t num;
} Nodes;
typedef struct {
	enum ConstraintType *type;
	size_t *node;
	size_t num;
} Constraints;
typedef struct {
	double *value;
	size_t *node;
	size_t num;
} Forces;
typedef struct {
	double *e; // Young's modulus
	double *a; // Cross-sectional area
	size_t *node1; // Start Nodes
	size_t *node2; // End Nodes
	size_t num;
} Bars;

// Solve Matrix
void solveMatrix(double *a, double *b, Nodes *nodes)
{
	size_t n = nodes->num;
	size_t i, j, l;
	double divisor, scale;

	for (i = 0; i < n; i++) {
		// Zero
		for (j = 0; j < i; j++) {
			scale = a[i*n + j];
			for (l = j + 1; l < n; l++) a[i*n + l] -= scale*a[j*n + l];
			b[i] -= scale*b[j];
		}

		// Divide
		divisor = a[i*n + i];
		for (j = i + 1; j < n; j++) a[i*n + j] /= divisor;
		b[i] /= divisor;
	}
	for (i = n - 1; i-- > 0;) {
		for (j = i + 1; j < n; j++) b[i] -= a[i*n + j]*b[j];
	}
}

// Show Results
void printResults(double *u, Bars *bars, Nodes *nodes)
{
	printf("Displacement:\n");
	for (size_t i = 0; i < nodes->num; i++) printf("Node %zu: %.4fmm\n", i, u[i]*1000.0);
	printf("\n\tStress:\t\tStrain:\n");
	for (size_t i = 0; i < bars->num; i++) {
		double strain = (u[bars->node1[i]] - u[bars->node2[i]])/(nodes->dis[bars->node1[i]] - nodes->dis[bars->node2[i]]);
		double stress = bars->e[i]*strain;
		printf("Bar %zu:\t%.2fMPa  \t%.5f\n", i, stress/1e6, strain);
	}
}

// Convert forces at nodes to force vector
void setForces(Forces *forces, Constraints *constraints, double *f, Nodes *nodes)
{
	for (size_t i = 0; i < nodes->num; i++) f[i] = 0.0;
	for (size_t i = 0; i < forces->num; i++) f[forces->node[i]] = forces->value[i];
	for (size_t i = 0; i < constraints->num; i++) {
		if (constraints->type[i] == FIXED) f[constraints->node[i]] = 0.0;
	}
}

// Find the stiffness matrix from bar info
void setStiffnessMatrix(Bars *bars, Constraints *constraints, Nodes *nodes, double *k)
{
	size_t n = nodes->num;
	size_t i, j;

	// Set matrix to all zeros
	for (i = 0; i < n; i++) for (j = 0; j < n; j++) k[i*n + j] = 0.0;

	// Setup matrix
	for (i = 0; i < bars->num; i++) {
		double length = fabs(nodes->dis[bars->node1[i]] - nodes->dis[bars->node2[i]]);
		double barK = bars->e[i]*bars->a[i]/length;
		k[bars->node1[i]*n + bars->node1[i]] += barK;
		k[bars->node1[i]*n + bars->node2[i]] += -barK;
		k[bars->node2[i]*n + bars->node1[i]] += -barK;
		k[bars->node2[i]*n + bars->node2[i]] += barK;
	}

	// Add constraints
	for (i = 0; i < constraints->num; i++) {
		if (constraints->type[i] == FIXED) {
			for (j = 0; j < n; j++) {
				k[j*n + constraints->node[i]] = 0.0;
				k[constraints->node[i]*n + j] = 0.0;
			}
			k[constraints->node[i]*n + constraints->node[i]] = 1.0;
		}
	}
}

// Main
int main()
{
	// Setup values
	Nodes nodes = {
		.dis = malloc(4*sizeof(double)),
		.num = 4
	};
	nodes.dis[0] = 0.0;
	nodes.dis[1] = 0.1;
	nodes.dis[2] = 0.2;
	nodes.dis[3] = 0.3;
	Bars bars = {
		.node1 = malloc(7*sizeof(size_t)),
		.node2 = malloc(7*sizeof(size_t)),
		.a = malloc(7*sizeof(double)),
		.e = malloc(7*sizeof(double)),
		.num = 7
	};
	bars.node1[0] = 0; bars.node2[0] = 1;
	bars.node1[1] = 0; bars.node2[1] = 1;
	bars.node1[2] = 0; bars.node2[2] = 1;
	bars.node1[3] = 1; bars.node2[3] = 2;
	bars.node1[4] = 1; bars.node2[4] = 2;
	bars.node1[5] = 2; bars.node2[5] = 3;
	bars.node1[6] = 0; bars.node2[6] = 3;
	bars.a[0] = bars.a[1] = bars.a[2] = 0.0001;
	bars.a[3] = bars.a[4] = 0.0002;
	bars.a[5] = 0.005;
	bars.a[6] = 0.000001;
	for(size_t i = 0; i < 7; i++) bars.e[i] = 200e9;
	Forces forces = {
		.value = malloc(1*sizeof(double)),
		.node = malloc(1*sizeof(size_t)),
		.num = 1
	};
	forces.value[0] = 10000.0;
	forces.node[0] = 3;
	Constraints constraints = {
		.type = malloc(1*sizeof(*constraints.type)),
		.node = malloc(1*sizeof(size_t)),
		.num = 1
	};
	constraints.type[0] = FIXED;
	constraints.node[0] = 0;

	// Set stiffness matrix and force vector
	double *k = malloc(sizeof(double)*nodes.num*nodes.num);
	double *f = malloc(sizeof(double)*nodes.num);
	setForces(&forces, &constraints, f, &nodes);
	setStiffnessMatrix(&bars, &constraints, &nodes, k);

	// Solve
	solveMatrix(k, f, &nodes);
	double *u = f;

	// Show Results
	printResults(u, &bars, &nodes);

	// free all mallocs
	free(nodes.dis);
	free(bars.node1);
	free(bars.node2);
	free(bars.a);
	free(bars.e);
	free(forces.value);
	free(forces.node);
	free(constraints.type);
	free(constraints.node);
	free(k);
	free(f);

	return 0;
}
