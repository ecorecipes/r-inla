#include "GMRFLib/GMRFLib.h"

int GMRFLib_ghq__intern(double *x, double *w, int n)
{
	/*
	 * Gauss-Hermite rule for the kernel exp(-x^2/2)/sqrt(2*pi). The nodes are the zeros of the probabilists' Hermite
	 * polynomial He_n. They start at the eigenvalues of the Jacobi matrix (Golub and Welsch, 1969) and take two Newton
	 * steps on the orthonormal recurrence q_0 = 1, q_{k+1}(x) = (x q_k(x) - sqrt(k) q_{k-1}(x)) / sqrt(k+1), with
	 * q_n'(x) = sqrt(n) q_{n-1}(x). The weights are 1 / (n q_{n-1}(x)^2) and sum to one. Nodes in increasing order.
	 */
	GMRFLib_ASSERT(n > 0 && n < 199, GMRFLib_EINVARG);

	gsl_matrix *J = gsl_matrix_calloc(n, n);
	gsl_vector *eval = gsl_vector_alloc(n);
	gsl_eigen_symm_workspace *work = gsl_eigen_symm_alloc(n);

	for (int k = 1; k < n; k++) {
		gsl_matrix_set(J, k, k - 1, sqrt((double) k));
		gsl_matrix_set(J, k - 1, k, sqrt((double) k));
	}
	gsl_eigen_symm(J, eval, work);
	gsl_sort_vector(eval);

	for (int i = 0; i < n; i++) {
		double z = gsl_vector_get(eval, i), q0 = 0.0, q1 = 1.0;

		for (int step = 0; step <= 2; step++) {
			q0 = 0.0;
			q1 = 1.0;
			for (int k = 0; k < n; k++) {
				double q2 = (z * q1 - sqrt((double) k) * q0) / sqrt(k + 1.0);

				q0 = q1;
				q1 = q2;
			}
			if (step < 2) {
				z -= q1 / (sqrt((double) n) * q0);
			}
		}
		x[i] = z;
		if (w) {
			w[i] = 1.0 / (n * q0 * q0);
		}
	}

	gsl_eigen_symm_free(work);
	gsl_vector_free(eval);
	gsl_matrix_free(J);

	return GMRFLib_SUCCESS;
}

int GMRFLib_ghq_abscissas(double **xp, int n)
{
	return GMRFLib_ghq(xp, NULL, n);
}

int GMRFLib_ghq_weights(double **wp, int n)
{
	return GMRFLib_ghq(NULL, wp, n);
}

#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wattributes"
__attribute__((target_clones(INLA_CLONE_TARGETS "default")))
int GMRFLib_ghq_ms(double **xp, double **wp, int n, double mean, double stdev)
{
	// the same for a given mean and stdev. Allocated new memory for xp and wp
	int i;
	double *xxp = NULL, *wwp = NULL;

	GMRFLib_ghq(&xxp, &wwp, n);
	Assert(xxp);
	Assert(wwp);

	*xp = aMalloc(n, double);
	*wp = aMalloc(n, double);

	Assert(*xp);
	Assert(*wp);
	for (i = 0; i < n; i++) {
		(*xp)[i] = xxp[i] * stdev + mean;
		(*wp)[i] = wwp[i];
	}
	return GMRFLib_SUCCESS;
}

#pragma GCC diagnostic pop

int GMRFLib_ghq(double **xp, double **wp, int n)
{
	/*
	 * return a pointer to the abscissas and the weights for the Gauss-Hermite quadrature for given `n' with kernel
	 * exp(-x^2/2)/sqrt(2*pi)
	 * 
	 * both abscissas and the weights are optional
	 * 
	 * an internal storage is used to store previously computed abscissas and weights 
	 */

	static map_ivp **abscissas = NULL;		       /* keep previous computed elements here */
	static map_ivp **weights = NULL;		       /* keep previous computed elements here */

	if (!abscissas) {
#pragma omp critical (Name_57dd787c76d8e98b908fbe47a9af2b183bc7a84a)
		if (!abscissas) {
			weights = Calloc(GMRFLib_CACHE_LEN(), map_ivp *);
			map_ivp **tmp = Calloc(GMRFLib_CACHE_LEN(), map_ivp *);

			abscissas = tmp;
		}
	}
	int idx = 0;

	GMRFLib_CACHE_SET_IDX(idx);

	if (!abscissas[idx]) {
#pragma omp critical (Name_144aa75e163ba7c9b9b2548a2c758b4aa2b19808)
		if (!abscissas[idx]) {
			map_ivp *tmp = Calloc(1, map_ivp);

			weights[idx] = Calloc(1, map_ivp);
			map_ivp_init(tmp);
			map_ivp_init(weights[idx]);
			abscissas[idx] = tmp;
		}
	}

	double *x = NULL, *w = NULL;
	void *ptr = NULL, *pptr = NULL;

	GMRFLib_ASSERT(n > 0, GMRFLib_EINVARG);
	if ((ptr = map_ivp_ptr(abscissas[idx], n))) {
		/*
		 * use previously computed. note that map_ivp_ptr returns a ptr to the stored ptr. 
		 */
		if (xp) {
			*xp = *((double **) ptr);
		}

		/*
		 * the weights should now be stored as well 
		 */
		if (wp) {
			pptr = map_ivp_ptr(weights[idx], n);
			GMRFLib_ASSERT(pptr, GMRFLib_ESNH);
			*wp = *((double **) pptr);
		}
	} else {
		/*
		 * compute new ones 
		 */

		// this storage is never free'd
		x = aMalloc(n, double);
		w = aMalloc(n, double);

		GMRFLib_ghq__intern(x, w, n);	       /* for the kernel exp(-x^2/2)/sqrt(2*pi) */

		/*
		 * reverse the order so its small to large, and sort the weights along 
		 */
		// GMRFLib_qsort2((void *) x, (size_t) n, sizeof(double), w, sizeof(double), NULL, 0, GMRFLib_dcmp);
		my_sort2_dd(x, w, n);
		map_ivp_set(abscissas[idx], n, (void *) x);
		map_ivp_set(weights[idx], n, (void *) w);

		if (xp) {
			*xp = x;			       /* return a ptr only */
		}
		if (wp) {
			*wp = w;			       /* return a ptr only */
		}
	}
	return GMRFLib_SUCCESS;
}
