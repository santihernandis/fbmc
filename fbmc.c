#include <stdio.h>
#include <time.h>
#include <math.h>
#include "mt19937.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define NDIM 2
#define N 30
#define N_RATIO 2   // The ratio big:small particles is 1:N_RATIO

/* Initialization variables */
const int mc_steps = 5e5;
const int therm_steps = 1e3;
const int output_steps = mc_steps/500;
const double packing_fraction = 0.2;
const double diameter = 1.0;  // Big particle one
const double delta  = 0.1;
const double deltaV = 0.005;
const double deltaP = 1.05;
const double maxP = 5000.0;
const int number_ratio = N_RATIO;

const double max_aspect = 3.0;  // These two values limit the shearness of the unit cell
const double max_angle = 0.95;



/* Simulation variables */
int n_particles = 0;
int n_small_particles = N-N/(N_RATIO+1);
double betaP = 0.01;
double radius[N];
double particle_volume[N];
double s[N][NDIM];
double box[NDIM][NDIM] = {{0.0,0.0},{0.0,0.0}};
double new_box[NDIM][NDIM];
double size_ratio = 0.3;



/* Matrix operations */
double module(double v[NDIM]){
    double sum = 0.0;
    for (int i=0;i<NDIM;i++) sum += v[i]*v[i];
    return sqrt(sum);
}
double determinant(double b[NDIM][NDIM]){
    if (NDIM!=2) return 0;
    double det = b[0][0]*b[1][1] - b[0][1]*b[1][0];
    return det;
}

void inverse(double m[NDIM][NDIM], double inv[NDIM][NDIM]){
    if (NDIM!=2) return;
    double det = determinant(m);
    double invdet = 1.0/det;

    inv[0][0] = m[1][1]*invdet;
    inv[0][1] = -m[0][1]*invdet;
    inv[1][0] = -m[1][0]*invdet;
    inv[1][1] = m[0][0]*invdet;
}

void mv_multiplication(double A[NDIM][NDIM], double u[NDIM], double v[NDIM]){
    for (int i=0;i<NDIM;i++){
        v[i] = 0.0;
        for (int j=0;j<NDIM;j++){
            v[i] += A[i][j]*u[j];
        }
    }
}


/* Functions */
double distance_squared(double si[NDIM], double sj[NDIM], double h[NDIM][NDIM]){
    double ds[NDIM];

    for (int d=0;d<NDIM;d++) {
        ds[d] = si[d] - sj[d];
        ds[d] -= round(ds[d]); 
    }

    double min_r2 = 1e20; 

    for(int i=-1; i<=1; i++){
        for(int j=-1; j<=1; j++){
            double ds_test[NDIM];
            ds_test[0] = ds[0] + (double)i;
            ds_test[1] = ds[1] + (double)j;

            double dr[NDIM];
            mv_multiplication(h, ds_test, dr);

            double r2 = 0.0;
            for (int d=0;d<NDIM;d++) {
                r2 += dr[d]*dr[d];
            }

            if (r2 < min_r2) {
                min_r2 = r2;
            }
        }
    }

    return min_r2;
}

int valid_cell(double h[NDIM][NDIM]){   // To discard sheared unit cells
    double a = sqrt(h[0][0]*h[0][0]+h[1][0]*h[1][0]);
    double b = sqrt(h[0][1]*h[0][1]+h[1][1]*h[1][1]);
    if (a<1.0 || b<1.0) return 0;

    double dot = h[0][0]*h[0][1]+h[1][0]*h[1][1];
    double cos_theta = dot/(a*b);
    if (cos_theta>max_angle || cos_theta<-max_angle) return 0;

    double aspect = a/b;
    if (aspect>max_aspect || aspect<1.0/max_aspect) return 0;

    return 1;
}

int change_volume(double betaP){
    double vold = determinant(box);
    
    for (int i=0;i<NDIM;i++){
        for (int j=0;j<NDIM;j++){
            new_box[i][j] = box[i][j];
        }
    }

    // Modifying the current box (upper triangular matrix)
    new_box[0][0] += (2*dsfmt_genrand()-1)*deltaV;
    new_box[1][1] += (2*dsfmt_genrand()-1)*deltaV;
    new_box[0][1] += (2*dsfmt_genrand()-1)*deltaV;
    new_box[1][0] = 0.0;

    // Discarding invalid cells
    if (valid_cell(new_box)==0) return 0;

    // Checking overlaps in fractionary coordinates
    for (int i=0;i<n_particles;i++){
        for (int j=i+1;j<n_particles;j++) {
            double r2 = distance_squared(s[i],s[j],new_box);
            double combined_radius = radius[i] + radius[j];
            if (r2 < combined_radius*combined_radius) return 0;
        }
    }

    // Acceptance rule
    double vnew = determinant(new_box);
    double acc=exp(-betaP*(vnew-vold)+n_particles*log(vnew/vold));
    if (dsfmt_genrand()<acc){
        for (int i=0;i<NDIM;i++){
            for (int j=0;j<NDIM;j++){
                box[i][j] = new_box[i][j];
            }
        }
        return 1;
    }

    return 0;
}

void contacts(){
    double contact_eps = 1e-2;
    for(int i = n_small_particles; i < n_particles; i++){

        int bb = 0;
        int bs = 0;

        for(int j = 0; j < n_particles; j++){
            if(j == i) continue;

            double r2 = distance_squared(s[i], s[j], box);
            double cutoff = radius[i]+radius[j];
            cutoff = cutoff*cutoff*(1.0+contact_eps);

            if(r2 < cutoff){
                if(j < n_small_particles) bs++;
                else bb++;
            }
        }

        printf("Big particle %d: BB = %d, BS = %d, total = %d\n",
               i+1-n_small_particles, bb, bs, bb + bs);
    }
}

void init(){    // Starts in square lattice (does not matter)
    int n = 0;
    int nside = ceil(sqrt((double)N));
    double a = 2.0*diameter;
    for (int i=0;i<nside;i++) {
        for (int j=0;j<nside;j++) {
            if (n >= N) break;
            s[n][0] = (double) i/nside;
            s[n][1] = (double) j/nside;
            n++;
        }
    }
    n_particles = n;

    double L = nside*a;
    box[0][0] = L;
    box[1][1] = L;
}

int move_particle(void){
    int i = (int)(n_particles*dsfmt_genrand());

    double s_new[NDIM];
    for (int d=0;d<NDIM;d++) {
        s_new[d] = s[i][d] + (2.0*dsfmt_genrand()-1.0)*delta;
        s_new[d] -= floor(s_new[d]);
    }

    for (int j=0;j<n_particles;j++) {
        if (j == i) continue;
        double r2 = distance_squared(s_new,s[j],box);
        double combined_radius = radius[i] + radius[j];
        if (r2 < combined_radius*combined_radius) return 0;
    }

    for (int d=0;d<NDIM;d++) {
        s[i][d] = s_new[d];
    }

    return 1;
}


void write_data(){  
    char buffer[128];
    sprintf(buffer, "states/coords.xyz");
    FILE* fp = fopen(buffer, "w");
    fprintf(fp, "%d\n", n_particles);
    fprintf(fp,
        "Lattice=\""
        "%lf %lf %lf "  
        "%lf %lf %lf "  
        "%lf %lf %lf\" "
        "Properties=pos:R:3:Radius:R:1\n",
        box[0][0], box[1][0], 0.0,
        box[0][1], box[1][1], 0.0,
        0.0, 0.0, 1.0
        );
    for(int n = 0; n < n_particles; ++n){
        double r_cart[NDIM];
        mv_multiplication(box,s[n],r_cart);
        fprintf(fp, "%lf %lf 0.0 %lf\n",r_cart[0],r_cart[1],radius[n]);
    }
    fclose(fp);
}

void set_packing_fraction(void){
    double volume = determinant(box);

    double total_particle_volume = 0.0;
    for (int i = 0; i < n_particles; i++) {
        total_particle_volume += M_PI*radius[i]*radius[i];
    }

    double target_volume = total_particle_volume / packing_fraction;
    double scale_factor = pow(target_volume / volume, 1.0 / NDIM);

    for(int i = 0; i < NDIM; ++i){
        for(int j = 0; j < NDIM; ++j){
            box[i][j] *= scale_factor;
        }
    } 
}

int main(int argc, char* argv[]){

    double size_ratio = 0.3;
    if (argc > 1) size_ratio = atof(argv[1]);

    for(int i = 0; i < N; ++i){
        if(i<n_small_particles) {
            radius[i] = 0.5 * size_ratio;
            if (NDIM==3) particle_volume[i] = M_PI * pow(radius[i], 3.0) / 6.0;
            else if (NDIM==2) particle_volume[i] = M_PI * pow(radius[i], 2.0);
        }
        else {
            radius[i] = 0.5;
            if (NDIM==3) particle_volume[i] = M_PI * pow(radius[i], 3.0) / 6.0;
            else if (NDIM==2) particle_volume[i] = M_PI * pow(radius[i], 2.0);
        }
    }

    init();

    set_packing_fraction();

    dsfmt_seed(time(NULL));

    // Thermalization of liquid phase
    int move_accepted = 0;
    for(int step = 0; step < therm_steps; ++step){
        for(int n = 0; n < n_particles; ++n){
            move_accepted += move_particle();
        }
    }

    // Increasing pressure
    int vol_accepted = 0;
    double vol_av = 0.0;
    for(int step = 0; step < mc_steps; ++step){
        for(int n = 0; n < n_particles; ++n){
            move_accepted += move_particle();
        }
        vol_accepted += change_volume(betaP);
        vol_av += determinant(box);

        if(step % output_steps == 0){
            move_accepted = 0;
            vol_accepted = 0;
            betaP *= deltaP;
            if (betaP>maxP) betaP = maxP;
        }
    }

    write_data();
    contacts();

    return 0;
}