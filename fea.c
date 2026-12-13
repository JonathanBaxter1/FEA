#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define NUM_NODES 3
#define NUM_BARS 3
#define NUM_FORCES 1
#define NUM_CONSTRAINTS 2

// Types
enum ConstraintType {
	FIXED,
	ROLLER_X,
	ROLLER_Y,
};
typedef struct {
	double *x;
	double *y;
	size_t count;
} Nodes;
typedef struct {
	enum ConstraintType *type;
	size_t *node;
	size_t count;
} Constraints;
typedef struct {
	double *x;
	double *y;
	size_t *node;
	size_t count;
} Forces;
typedef struct {
	double *e; // Young's modulus
	double *a; // Cross-sectional area
	size_t *node1; // Start Nodes
	size_t *node2; // End Nodes
	size_t count;
} Bars;
typedef struct {
	double *data;
	size_t size;
} Matrix;
typedef struct {
	double *data;
	size_t size;
} Vector;

// Solve Matrix (destroys both matrix and vector)
void solveMatrix(Matrix *matrix, Vector *vector)
{
	double *a = matrix->data;
	double *b = vector->data;
	size_t n = vector->size;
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
void printResults(Vector *result, Bars *bars, Nodes *nodes)
{
	double *u = result->data;
	printf("Displacement:\n");
	for (size_t i = 0; i < nodes->count; i++) printf("Node %zu: (%.4fmm, %.4fmm)\n", i, u[2*i]*1000.0, u[2*i + 1]*1000.0);
	printf("\n\tStress:\t\tStrain:\n");
	for (size_t i = 0; i < bars->count; i++) {
		size_t n1 = bars->node1[i];
		size_t n2 = bars->node2[i];
		double uX = u[2*n1] - u[2*n2];
		double uY = u[2*n1 + 1] - u[2*n2 + 1];
		double lX = nodes->x[n2] - nodes->x[n1];
		double lY = nodes->y[n2] - nodes->y[n1];
		double strain = -(uX*lX + uY*lY)/(lX*lX + lY*lY);
//		double strain = sqrt(uX*uX + uY*uY)/sqrt(lX*lX + lY*lY);
		double stress = bars->e[i]*strain;
		printf("Bar %zu:\t%.2fMPa  \t%.5f\n", i, stress/1e6, strain);
	}
}

// Convert forces at nodes to force vector
void setForces(Forces *forces, Constraints *constraints, Vector *fVector)
{
	double *f = fVector->data;
	for (size_t i = 0; i < fVector->size; i++) f[i] = 0.0;
	for (size_t i = 0; i < forces->count; i++) {
		f[2*forces->node[i]] = forces->x[i];
		f[2*forces->node[i] + 1] = forces->y[i];
	}
	for (size_t i = 0; i < constraints->count; i++) {
		if (constraints->type[i] == FIXED) {
			f[2*constraints->node[i]] = 0.0;
			f[2*constraints->node[i] + 1] = 0.0;
		} else if (constraints->type[i] == ROLLER_Y) {
			f[2*constraints->node[i]] = 0.0;
		} else if (constraints->type[i] == ROLLER_X) {
			f[2*constraints->node[i] + 1] = 0.0;
		}
	}
}

// Find the stiffness matrix from bar info
void setStiffnessMatrix(Bars *bars, Constraints *constraints, Nodes *nodes, Matrix *matrix)
{
	double *k = matrix->data;
	size_t sz = matrix->size;
	size_t n = nodes->count;
	size_t i, j;

	// Set matrix to all zeros
	for (i = 0; i < sz; i++) for (j = 0; j < sz; j++) k[i*sz + j] = 0.0;

	// Setup matrix
	for (i = 0; i < bars->count; i++) {
		size_t n1 = bars->node1[i];
		size_t n2 = bars->node2[i];
		double lX = nodes->x[n2] - nodes->x[n1];
		double lY = nodes->y[n2] - nodes->y[n1];
		double length = sqrt(lX*lX + lY*lY);
		double barK = bars->e[i]*bars->a[i]/length;
//		double angle = atan2(lY, lX);
//		double c = cos(angle), s = sin(angle);
		double c = lX/length, s = lY/length;

		k[(n1*2)*sz + (n1*2)] += barK*c*c;
		k[(n1*2)*sz + (n1*2 + 1)] += barK*c*s;
		k[(n1*2 + 1)*sz + (n1*2)] += barK*c*s;
		k[(n1*2 + 1)*sz + (n1*2 + 1)] += barK*s*s;

		k[(n1*2)*sz + (n2*2)] += -barK*c*c;
		k[(n1*2)*sz + (n2*2 + 1)] += -barK*c*s;
		k[(n1*2 + 1)*sz + (n2*2)] += -barK*c*s;
		k[(n1*2 + 1)*sz + (n2*2 + 1)] += -barK*s*s;

		k[(n2*2)*sz + (n1*2)] += -barK*c*c;
		k[(n2*2)*sz + (n1*2 + 1)] += -barK*c*s;
		k[(n2*2 + 1)*sz + (n1*2)] += -barK*c*s;
		k[(n2*2 + 1)*sz + (n1*2 + 1)] += -barK*s*s;

		k[(n2*2)*sz + (n2*2)] += barK*c*c;
		k[(n2*2)*sz + (n2*2 + 1)] += barK*c*s;
		k[(n2*2 + 1)*sz + (n2*2)] += barK*c*s;
		k[(n2*2 + 1)*sz + (n2*2 + 1)] += barK*s*s;
	}

	// Add constraints
	for (i = 0; i < constraints->count; i++) {
		for (j = 0; j < sz; j++) {
			if (constraints->type[i] == FIXED || constraints->type[i] == ROLLER_Y) {
				k[j*sz + 2*constraints->node[i]] = 0.0;
				k[2*constraints->node[i]*sz + j] = 0.0;
			}
			if (constraints->type[i] == FIXED || constraints->type[i] == ROLLER_X) {
				k[j*sz + 2*constraints->node[i] + 1] = 0.0;
				k[(2*constraints->node[i] + 1)*sz + j] = 0.0;
			}
		}
		if (constraints->type[i] == FIXED || constraints->type[i] == ROLLER_Y) {
			k[2*constraints->node[i]*sz + 2*constraints->node[i]] = 1.0;
		}
		if (constraints->type[i] == FIXED || constraints->type[i] == ROLLER_X) {
			k[(2*constraints->node[i] + 1)*sz + 2*constraints->node[i] + 1] = 1.0;
		}
	}
}

// Main
int main()
{
	// Setup values
	Nodes nodes = {
		.x = malloc(NUM_NODES*sizeof(double)),
		.y = malloc(NUM_NODES*sizeof(double)),
		.count = NUM_NODES,
	};
	nodes.x[0] = 0.0; nodes.y[0] = 1.0;
	nodes.x[1] = -1.0; nodes.y[1] = 0.0;
	nodes.x[2] = 1.0; nodes.y[2] = 0.0;
	Bars bars = {
		.node1 = malloc(NUM_BARS*sizeof(size_t)),
		.node2 = malloc(NUM_BARS*sizeof(size_t)),
		.a = malloc(NUM_BARS*sizeof(double)),
		.e = malloc(NUM_BARS*sizeof(double)),
		.count = NUM_BARS,
	};
	bars.node1[0] = 0; bars.node2[0] = 1;
	bars.node1[1] = 0; bars.node2[1] = 2;
	bars.node1[2] = 1; bars.node2[2] = 2;
	for(size_t i = 0; i < NUM_BARS; i++) bars.e[i] = 200e9;
	for(size_t i = 0; i < NUM_BARS; i++) bars.a[i] = 0.0001;
	Forces forces = {
		.x = malloc(NUM_FORCES*sizeof(double)),
		.y = malloc(NUM_FORCES*sizeof(double)),
		.node = malloc(NUM_FORCES*sizeof(size_t)),
		.count = NUM_FORCES,
	};
	forces.x[0] = 0.0;
	forces.y[0] = -10000.0;
	forces.node[0] = 0;
	Constraints constraints = {
		.type = malloc(NUM_CONSTRAINTS*sizeof(*constraints.type)),
		.node = malloc(NUM_CONSTRAINTS*sizeof(size_t)),
		.count = NUM_CONSTRAINTS,
	};
	constraints.type[0] = FIXED; constraints.node[0] = 1;
	constraints.type[1] = ROLLER_X; constraints.node[1] = 2;
	Matrix k = {
		.data = malloc(NUM_NODES*2*NUM_NODES*2*sizeof(double)),
		.size = NUM_NODES*2,
	};
	Vector f = {
		.data = malloc(NUM_NODES*2*sizeof(double)),
		.size = NUM_NODES*2,
	};

	// Set stiffness matrix and force vector
	setForces(&forces, &constraints, &f);
	setStiffnessMatrix(&bars, &constraints, &nodes, &k);

	// Solve
	solveMatrix(&k, &f);

	// Show Results
	printResults(&f, &bars, &nodes);

	// free all mallocs
	free(nodes.x);
	free(nodes.y);
	free(bars.node1);
	free(bars.node2);
	free(bars.a);
	free(bars.e);
	free(forces.x);
	free(forces.y);
	free(forces.node);
	free(constraints.type);
	free(constraints.node);
	free(k.data);
	free(f.data);

	return 0;
}
