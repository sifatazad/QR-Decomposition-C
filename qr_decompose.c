#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#define max_iter 500
#define TOLERANCE 1e-8
#define Abs(x) ((x)>=0?(x):-(x))

static int total_row(FILE *fp) {
    int n=0;
    char line[10000];
    while (fgets(line,10000,fp)!=NULL) {
        n++;
    }
    rewind(fp);
    return n;
}

static void mat_mul(double **A, double **B, double **ans,
    const int m, const int n, const int k) {
    for (int row=0; row<m; row++) {
        for (int i=0; i<k; i++) {
            double s=0;
            for (int col=0; col<n; col++) {
                s+=A[row][col]*B[col][i];
            }
            ans[row][i]=s;
        }
    }
}

static double dot_product(double *a, double *b, const int n) {
    double s=0;
    for (int i=0; i<n; i++) {
        s+=a[i]*b[i];
    }
    return s;
}

static void add_matrix(double *a, double *b, double *c, const int n) {
    for (int i=0; i<n; i++) {
        c[i]= a[i]+b[i];
    }
}

static void make_Q_R(double **A, double **Q, double **R, const int n) {
    for (int i=0; i<n; i++) {
        for (int j=0; j<n; j++) {
            R[i][j]= 0;
        }
    }

    for (int step=0; step<n; step++) {
        double *unit= malloc(sizeof(double)*n);
        if (!unit) {
            return;
        }

        double *current_col= malloc(sizeof(double)*n);
        if (!current_col) {
            free(unit);
            return;
        }

        for (int i=0; i<n; i++) {
            current_col[i]= A[i][step];
        }

        double *sum_mat= malloc(sizeof(double)*n);
        if (!sum_mat) {
            free(unit);
            free(current_col);
            return;
        }

        for (int i=0; i<n; i++) {
            sum_mat[i]=0;
        }

        for (int i=0; i<step; i++) {
            // it's previous unit matrix
            for (int j=0; j<n; j++) {
                unit[j]= Q[j][i];
            }

            double dot= dot_product(current_col,unit,n);
            R[i][step]= dot;

            for (int j=0; j<n; j++) {
                sum_mat[j]+= unit[j]*dot;
            }
        }

        for (int i=0; i<n; i++) {
            current_col[i]-= sum_mat[i];
        }

        double s=0;
        for (int i=0; i<n; i++) {
            s+=current_col[i]*current_col[i];
        }
        s=sqrt(s);

        for (int i=0; i<n; i++) {
            current_col[i]/= s;
        }

        for (int i=0; i<n; i++) {
            Q[i][step]=current_col[i];
        }
        R[step][step]=s;

        free(unit);
        free(current_col);
        free(sum_mat);
    }
}

static void eigen_value(FILE *fp, double *ans) {
    int n= total_row(fp);

    double **A= malloc(sizeof(double*)*n);
    if (!A) {;
        return;
    }

    for (int i=0; i<n; i++) {
        A[i]= malloc(sizeof(double)*n);
        if (!A[i]) {
            free(A);
            return;
        }
    }

    double **Q= malloc(sizeof(double*)*n);
    if (!Q) {
        for (int i=0; i<n; i++) {
            free(A[i]);
        }
        free(A);
        return;
    }

    for (int i=0; i<n; i++) {
        Q[i]= malloc(sizeof(double)*n);
        if (!Q[i]) {
            for (int ii=0; ii<n; ii++) {
                free(A[ii]);
            }
            free(A);
            free(Q);
            return;
        }
    }

    double **R= malloc(sizeof(double*)*n);
    if (!R) {
        for (int i=0; i<n; i++) {
            free(A[i]);
        }
        free(A);
        for (int i=0; i<n; i++) {
            free(Q[i]);
        }
        free(Q);
        return;
    }

    for (int i=0; i<n; i++) {
        R[i]= malloc(sizeof(double)*n);
        if (!R[i]) {
            for (int ii=0; ii<n; ii++) {
                free(A[ii]);
            }
            free(A);
            for (int ii=0; ii<n; ii++) {
                free(Q[ii]);
            }
            free(Q);
            free(R);
            return;
        }
    }

    double **next_A= malloc(sizeof(double*)*n);
    if (!next_A) {
        for (int ii=0; ii<n; ii++) {
            free(A[ii]);
        }
        free(A);
        for (int ii=0; ii<n; ii++) {
            free(Q[ii]);
        }
        free(Q);
        for (int ii=0; ii<n; ii++) {
            free(R[ii]);
        }
        free(R);
        return;
    }

    for (int i=0; i<n; i++) {
        next_A[i]= malloc(sizeof(double)*n);
        if (!next_A[i]) {
            for (int ii=0; ii<n; ii++) {
                free(A[ii]);
            }
            free(A);
            for (int ii=0; ii<n; ii++) {
                free(Q[ii]);
            }
            free(Q);
            for (int ii=0; ii<n; ii++) {
                free(R[ii]);
            }
            free(R);
            free(next_A);
            return;
        }
    }

    for (int i=0; i<n; i++) {
        for (int j=0; j<n; j++) {
            fscanf(fp,"%lf\t",&A[i][j]);
        }
    }
    rewind(fp);

    make_Q_R(A,Q,R,n);

    // for (int i=0; i<n; i++) {
    //     for (int j=0; j<n; j++) {
    //         printf("%.4lf\t",Q[i][j]);
    //     }
    //     printf("\n");
    // }
    // printf("\n\n");
    // for (int i=0; i<n; i++) {
    //     for (int j=0; j<n; j++) {
    //         printf("%.4lf\t",R[i][j]);
    //     }
    //     printf("\n");
    // }

    for (int it=0; it<max_iter; it++) {
        int check=0;

        mat_mul(R,Q,next_A,n,n,n);

        for (int i=0; i<n; i++) {
            for (int j=0; j<n; j++) {
                if (Abs(next_A[i][j]-A[i][j])<TOLERANCE) {
                    check++;
                }
            }
        }

        if (check==n*n) {
            for (int i=0; i<n; i++) {
                ans[i]= next_A[i][i];
            }
            // printf("%d\n",it);
            return;
        }

        for (int i=0; i<n; i++) {
            for (int j=0; j<n; j++) {
                A[i][j]= next_A[i][j];
            }
        }

        make_Q_R(A,Q,R,n);
    }

    for (int i=0; i<n; i++) {
        ans[i]= A[i][i];
    }
    return;

    // free
    for (int ii=0; ii<n; ii++) {
        free(A[ii]);
    }
    free(A);
    for (int ii=0; ii<n; ii++) {
        free(Q[ii]);
    }
    free(Q);
    for (int ii=0; ii<n; ii++) {
        free(R[ii]);
    }
    free(R);
    for (int ii=0; ii<n; ii++) {
        free(next_A[ii]);
    }
    free(next_A);
}

static void eigen_value_without_file(double **A, double *ans, const int n) {
    double **Q= malloc(sizeof(double*)*n);
    if (!Q) {
        return;
    }

    for (int i=0; i<n; i++) {
        Q[i]= malloc(sizeof(double)*n);
        if (!Q[i]) {
            free(Q);
            return;
        }
    }

    double **R= malloc(sizeof(double*)*n);
    if (!R) {
        for (int i=0; i<n; i++) {
            free(Q[i]);
        }
        free(Q);
        return;
    }

    for (int i=0; i<n; i++) {
        R[i]= malloc(sizeof(double)*n);
        if (!R[i]) {
            for (int ii=0; ii<n; ii++) {
                free(Q[ii]);
            }
            free(Q);
            free(R);
            return;
        }
    }

    double **next_A= malloc(sizeof(double*)*n);
    if (!next_A) {
        for (int ii=0; ii<n; ii++) {
            free(Q[ii]);
        }
        free(Q);
        for (int ii=0; ii<n; ii++) {
            free(R[ii]);
        }
        free(R);
        return;
    }

    for (int i=0; i<n; i++) {
        next_A[i]= malloc(sizeof(double)*n);
        if (!next_A[i]) {
            for (int ii=0; ii<n; ii++) {
                free(Q[ii]);
            }
            free(Q);
            for (int ii=0; ii<n; ii++) {
                free(R[ii]);
            }
            free(R);
            free(next_A);
            return;
        }
    }

    make_Q_R(A,Q,R,n);

    // for (int i=0; i<n; i++) {
    //     for (int j=0; j<n; j++) {
    //         printf("%.4lf\t",Q[i][j]);
    //     }
    //     printf("\n");
    // }
    // printf("\n\n");
    // for (int i=0; i<n; i++) {
    //     for (int j=0; j<n; j++) {
    //         printf("%.4lf\t",R[i][j]);
    //     }
    //     printf("\n");
    // }

    for (int it=0; it<max_iter; it++) {
        int check=0;

        mat_mul(R,Q,next_A,n,n,n);

        for (int i=0; i<n; i++) {
            for (int j=0; j<n; j++) {
                if (Abs(next_A[i][j]-A[i][j])<TOLERANCE) {
                    check++;
                }
            }
        }

        if (check==n*n) {
            for (int i=0; i<n; i++) {
                ans[i]= next_A[i][i];
            }
            // printf("%d\n",it);
            return;
        }

        for (int i=0; i<n; i++) {
            for (int j=0; j<n; j++) {
                A[i][j]= next_A[i][j];
            }
        }

        make_Q_R(A,Q,R,n);
    }

    for (int i=0; i<n; i++) {
        ans[i]= A[i][i];
    }
    return;

    // free
    for (int ii=0; ii<n; ii++) {
        free(Q[ii]);
    }
    free(Q);
    for (int ii=0; ii<n; ii++) {
        free(R[ii]);
    }
    free(R);
    for (int ii=0; ii<n; ii++) {
        free(next_A[ii]);
    }
    free(next_A);
}

int main() {
    FILE *fp= fopen("C:/Users/Rifat/Downloads/50x50_random_matrix.txt","r");
    if (!fp) {
        return 1;
    }

    int n= total_row(fp);

    double *ans= malloc(sizeof(double)*n);
    if (!ans) {
        fclose(fp);
        return 1;
    }

    eigen_value(fp,ans);
    for (int i=0; i<n; i++) {
        printf("%.6lf\n",ans[i]);
    }

    fclose(fp);
    free(ans);
}