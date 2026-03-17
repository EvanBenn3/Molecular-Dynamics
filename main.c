#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdbool.h>

typedef struct {
    char type[3];
    float x, y, z;
    float vx, vy, vz;
    float ax, ay, az;
    float ax_old, ay_old, az_old;
    float mass;
    float epsilon;
    float sigma;
} Atom;

typedef struct {
    int order;
    int atom1, atom2;
    float k;
    float r0;
} Bond;

int main() {
    Atom atoms[3];
    int atomsLength = 3;

    Bond bonds[2];
    int bondsLength = 2;

    atoms[0] = (Atom){"C", 0, -1.54, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 12.01, 0.07, 3.4};
    atoms[1] = (Atom){"C", 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 12.01, 0.07, 3.4};
    atoms[2] = (Atom){"C", 0, 0, 1.54, 0, 0, 0, 0, 0, 0, 0, 0, 0, 12.01, 0.07, 3.4};

    bonds[0] = (Bond){1, 0, 1, 200, 1.54};
    bonds[1] = (Bond){2, 1, 2, 200, 1.54};

    int steps = 500;
    float timeStep = 0.01;

    FILE* bondscsv = fopen("bonds.csv", "w");

    fprintf(bondscsv, "atom1,atom2,bond_order\n");

    for (int i = 0; i < bondsLength; i++) {
        fprintf(bondscsv, "%d,%d,%d\n", bonds[i].atom1, bonds[i].atom2, bonds[i].order);
    }

    fclose(bondscsv);

    FILE* atomscsv = fopen("atoms.csv", "w");

    fprintf(atomscsv, "step,atom_id,type,x,y,z\n");

    for (int i = 0; i < steps; i++) {
        for (int j = 0; j < atomsLength; j++) {
            atoms[j].vx += 0.5 * (atoms[j].ax_old + atoms[j].ax) * timeStep;
            atoms[j].vy += 0.5 * (atoms[j].ay_old + atoms[j].ay) * timeStep;
            atoms[j].vz += 0.5 * (atoms[j].az_old + atoms[j].az) * timeStep;

            atoms[j].ax_old = atoms[j].ax;
            atoms[j].ay_old = atoms[j].ay;
            atoms[j].az_old = atoms[j].az;

            atoms[j].x += atoms[j].vx * timeStep + 0.5 * atoms[j].ax * (timeStep * timeStep);
            atoms[j].y += atoms[j].vy * timeStep + 0.5 * atoms[j].ay * (timeStep * timeStep);
            atoms[j].z += atoms[j].vz * timeStep + 0.5 * atoms[j].az * (timeStep * timeStep);

            atoms[j].ax = 0;
            atoms[j].ay = 0;
            atoms[j].az = 0;
            fprintf(atomscsv, "%d,%d,%s,%f,%f,%f\n", i, j, atoms[j].type, atoms[j].x, atoms[j].y, atoms[j].z);  
        }

        for (int j = 0; j < bondsLength; j++) {
            Atom *a = &atoms[bonds[j].atom1];
            Atom *b = &atoms[bonds[j].atom2];

            float dx = b->x - a->x;
            float dy = b->y - a->y;
            float dz = b->z - a->z;

            float r = sqrtf(dx*dx + dy*dy + dz*dz);

            float k_effective = bonds[j].k * bonds[j].order;
            float f_spring = k_effective * (r - bonds[j].r0);

            double ux = dx / r;
            double uy = dy / r;
            double uz = dz / r;

            double dvx = b->vx - a->vx;
            double dvy = b->vy - a->vy;
            double dvz = b->vz - a->vz;
            double v_rel = dvx*ux + dvy*uy + dvz*uz;

            double gamma = 5; // adjust to taste
            double f_damp = gamma * v_rel;

            // total force magnitude along bond
            double f_total = f_spring + f_damp;

            // force components
            double fx = f_total * ux;
            double fy = f_total * uy;
            double fz = f_total * uz;

            a->ax += fx / a->mass;
            a->ay += fy / a->mass;
            a->az += fz / a->mass;

            b->ax -= fx / b->mass;
            b->ay -= fy / b->mass;
            b->az -= fz / b->mass;
        }

        bool isBonded = false;
        for (int j = 0; j < atomsLength; j++) {
            for (int k = j+1; k < atomsLength; k++) {
                for (int l = 0; l < bondsLength; l++) {
                    if (j == bonds[l].atom1 && k == bonds[l].atom2 || k == bonds[l].atom1 && j == bonds[l].atom2) {
                        isBonded = true;
                        break;
                    }
                }
                if (!isBonded) {
                    float dx = atoms[k].x - atoms[j].x;
                    float dy = atoms[k].y - atoms[j].y;
                    float dz = atoms[k].z - atoms[j].z;
                    float r2 = dx*dx + dy*dy + dz*dz;
                    float r = sqrtf(r2);

                    float sigma = 0.5 * (atoms[k].sigma + atoms[j].sigma);
                    float epsilon = sqrtf(atoms[k].epsilon * atoms[j].epsilon);

                    float sr2 = (sigma*sigma) / r2;
                    float sr6 = sr2*sr2*sr2;
                    float sr12 = sr6*sr6;

                    float fmag = 24*epsilon * (2*sr12 - sr6) / r;

                    float ux = dx / r;
                    float uy = dy / r;
                    float uz = dz / r;

                    float fx = fmag * ux;
                    float fy = fmag * uy;
                    float fz = fmag * uz;

                    atoms[k].ax += fx / atoms[k].mass;
                    atoms[k].ay += fy / atoms[k].mass;
                    atoms[k].az += fz / atoms[k].mass;

                    atoms[j].ax -= fx / atoms[j].mass;
                    atoms[j].ay -= fy / atoms[j].mass;
                    atoms[j].az -= fz / atoms[j].mass;
                }
                isBonded = false;
            }
        }
    }

    fclose(atomscsv);
    
    return 0;
}