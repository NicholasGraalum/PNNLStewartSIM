#include <stdio.h>
#include <math.h>
#include <iostream>
#include <Eigen/Dense>
#include <raylib.h>
#include <rlgl.h>
#include <raymath.h>

/* -------Assumptions--------
	* all angular calculations are done in radian and not degrees
	* distances and values calculated here are arbitrary and based on the siemens drawing
	  done by theodore toea
	* limb_max and limb_min being based around the height from base to platform and the fore_limb
*/

// Function decleartions
static void initMotors();
static void initStewart();
static bool calcRotationMatrix(double alpha, double beta, double rho);
static bool calcForeLimbPos();
static void step(char ang, double step);
Vector3 toRayLibCoord(const Eigen::Vector3d& v);

// constansts and global variables initialized and defined at the start of int main
const double pi = 3.14159265358979323846;
double AB_Dist, base_ang, top_ang, base_radius, top_radius;
double limb, forelimb, fore_ang,limb_max, limb_min;

double z_offset;

// Points for the platform and base as well as the motors and center of the top platform  
Eigen::Vector3d topPoints[6];
Eigen::Vector3d basePoints[6];
Eigen::Vector3d foreLimbs[6];
Eigen::Vector3d top_center;
bool checkLimb = true, checkForeLimb = true;

struct motor {
	double limb = 0.0;
	double theta = 0.0;
	Eigen::Vector3d armdir;
};
struct motor motors[6];

// rotations for the platform in relation to it's frame and the relating rotation matrix
double dAlpha = 0.0, dBeta = 0.0, dRho = 0.0;
Eigen::Matrix3d r_matrix = Eigen::Matrix3d::Identity();

static void printPlatformVals()
{
	printf("---------------- TOP PLATE ----------------\n");
	for (int i = 0; i < 6; i++)
	{
		printf("b_%d : (%.3f, %.3f, %.3f)\n", i + 1, topPoints[i](0), topPoints[i](1), topPoints[i](2));
	}
	printf("--------------- BASE PLATE ----------------\n");
	for (int i = 0; i < 6; i++)
	{
		printf("a_%d : (%.3f, %.3f, %.3f)\n", i + 1, basePoints[i].x(), basePoints[i].y(), basePoints[i].z());
	}
}

static void printRotationMatrix()
{
	printf("---------------- Rotation Matrix ----------------\n");
	for (int i = 0; i < 9; i++)
	{
		if ((i % 3) == 0) printf("|");
		printf(" %.3f | ", r_matrix(i/3, i % 3));
		if (((i + 1) % 3) == 0) printf("\n");
	}
}

static void printMotors()
{
	printf("---------------- Motors ----------------\n");
	for (int i = 0; i < 6; i++)
	{
		printf("motor @ (a_%d, b_%d) limb : %.3f , angle : %.3f , ", i+1, i+1, motors[i].limb, motors[i].theta);
		printf("fore_limb : %.3f %.3f %.3f\n", foreLimbs[i].x(), foreLimbs[i].y(), foreLimbs[i].z());
	}
}

// set the motors back to the original position, based on which way the forelimb should face
static void initMotors()
{
	for (int i = 0; i < 6; i++)
	{
		motors[i].theta = 0.0;
		motors[i].limb = 0.0;
		motors[i].armdir = foreLimbs[i].normalized();
	}

}

// Initialize the stewart platform given the values of the platform, base plate and the limbs
static void initStewart()
{
	// points positions for the base and top with respect to their own frames, math found in kinematics papers
	basePoints[0] << base_radius * sin(base_ang - pi / 6), -base_radius * cos(base_ang - pi / 6), 0;
	basePoints[1] << base_radius * sin(base_ang - pi / 6), base_radius * cos(base_ang - pi / 6), 0;
	basePoints[2] << base_radius * cos(base_ang), base_radius* sin(base_ang), 0;
	basePoints[3] << -base_radius * cos(pi / 3 - base_ang), -base_radius * sin(pi / 3 - base_ang), 0;
	basePoints[4] << -base_radius * cos(pi / 3 - base_ang), base_radius * sin(pi / 3 - base_ang), 0;
	basePoints[5] << base_radius * cos(base_ang), -base_radius * sin(base_ang), 0;

	topPoints[0] << -top_radius * sin(pi / 6 - top_ang), -top_radius * cos(pi / 6 - top_ang), 0;
	topPoints[1] << -top_radius * sin(pi / 6 - top_ang), top_radius * cos(pi / 6 - top_ang), 0;
	topPoints[2] << top_radius * cos(top_ang), top_radius* sin(top_ang), 0;
	topPoints[3] << -top_radius * cos(pi / 3 - top_ang), -top_radius * sin(pi / 3 - top_ang), 0;
	topPoints[4] << -top_radius * cos(pi / 3 - top_ang), top_radius * sin(pi / 3 - top_ang), 0;
	topPoints[5] << top_radius * cos(top_ang), -top_radius * sin(top_ang), 0;

	// Forelimbs positions at the initial state, math for defining these was found through trial and error
	foreLimbs[0] << (basePoints[0].x() / abs(basePoints[0].x())) * cos(fore_ang - pi / 2) * forelimb, (basePoints[0].y() / abs(basePoints[0].y()))* sin(fore_ang - pi / 2)* forelimb, 0.0;
	foreLimbs[1] << (basePoints[1].x() / abs(basePoints[1].x())) * cos(fore_ang - pi / 2) * forelimb, (basePoints[1].y() / abs(basePoints[1].y()))* sin(fore_ang - pi / 2)* forelimb, 0.0;
	foreLimbs[2] << (basePoints[2].x() / abs(basePoints[2].x())) * cos(fore_ang - (3 * pi) / 2) * forelimb, (basePoints[2].y() / abs(basePoints[2].y()))* sin(fore_ang - (3 * pi) / 2)* forelimb, 0.0;
	foreLimbs[3] << (basePoints[3].x() / abs(basePoints[3].x())) * cos((5 * pi) / 6 - fore_ang) * forelimb, (basePoints[3].y() / abs(basePoints[3].y()))* sin((5 * pi) / 6 - fore_ang)* forelimb, 0.0;
	foreLimbs[4] << (basePoints[4].x() / abs(basePoints[4].x())) * cos((5 * pi) / 6 - fore_ang) * forelimb, (basePoints[4].y() / abs(basePoints[4].y()))* sin((5 * pi) / 6 - fore_ang)* forelimb, 0.0;
	foreLimbs[5] << (basePoints[5].x() / abs(basePoints[5].x())) * cos(fore_ang - (3 * pi) / 2) * forelimb, (basePoints[5].y() / abs(basePoints[5].y()))* sin(fore_ang - (3 * pi) / 2)* forelimb, 0.0;

	// global terms
	AB_Dist = sqrt(pow(limb, 2) - pow(((foreLimbs[0] + basePoints[0]) - topPoints[0]).norm(), 2));
	top_center << 0, 0, AB_Dist;

	// initialize the motors
	initMotors();

	printf("Initialized stewart metrics:\n");
	printf("\tlimb : %.3fmm\n\tforelimb : %.3fmm\n\tmax BP_dist : %.3fmm\n\tmin BP_dist : %.3fmm\n\tAB_Dist : %.3f\n", limb, forelimb, limb_max, limb_min,AB_Dist);
	printf("Base Plate:\n\tradius : %.3f\n\tangle offset : %.3f\n", base_radius, base_ang);
	printf("Platform:\n\tradius : %.3f\n\tangle offset : %.3f\n", top_radius, top_ang);
}

// Calculate the position of the ForeLimbs
static bool calcForeLimbPos()
{
	double theta[6];
	// check to see if the limbs can reach each other
	for (int i = 0; i < 6; i++)
	{
		Eigen::Vector3d L = top_center + r_matrix * topPoints[i] - basePoints[i];
		
		double M = 2 * forelimb * (L.dot(motors[i].armdir));
		double N = 2 * forelimb * L.z();
		double K = L.squaredNorm() + forelimb * forelimb - limb * limb;
		double R = std::hypot(M, N);

		if (R < 1e-9 || std::abs(K) > R) return false; // divide by zero or limb is unreachable

		double phi = std::atan2(N, M);
		double delta = std::acos(K / R);
		double t1 = std::remainder(phi + delta, 2 * pi);
		double t2 = std::remainder(phi - delta, 2 * pi);

		double prev = motors[i].theta;
		theta[i] = std::abs(t1 - prev) < std::abs(t2 - prev) ? t1 : t2;

	}

	// if all limb pairs are reachable, rotate the motors to the desired angle
	for (int i = 0; i < 6; i++)
	{
		motors[i].theta = theta[i];
		foreLimbs[i] = forelimb * (std::cos(theta[i]) * motors[i].armdir 
			+ std::sin(theta[i]) * Eigen::Vector3d::UnitZ());
		motors[i].limb = (top_center + r_matrix * topPoints[i] - basePoints[i]).norm();
	}
	return true; // all of the limbs could reach the desired position
}

// Calculate the rotation matrix given the alpha beta and rho
static bool calcRotationMatrix(double alpha, double beta, double rho)
{
	Eigen::Matrix3d prev = r_matrix;
	r_matrix = (Eigen::AngleAxisd(rho, Eigen::Vector3d::UnitZ())
		* Eigen::AngleAxisd(beta, Eigen::Vector3d::UnitY())
		* Eigen::AngleAxisd(alpha, Eigen::Vector3d::UnitX())).toRotationMatrix();

	if (calcForeLimbPos()) return true;
	r_matrix = prev;
	return false;
}

// stepping a given angle
static void step(char ang, double step)
{
	double alpha = dAlpha, beta = dBeta, rho = dRho;
	switch (ang)
	{
	case 'a':
		alpha += step;
		break;
	case 'b':
		beta += step;
		break;
	case 'r':
		rho += step;
		break;
	}
	system("cls");
	checkLimb = true;
	checkForeLimb = true;
	if (calcRotationMatrix(alpha, beta, rho))
	{
		dAlpha = alpha;
		dBeta = beta;
		dRho = rho;
	}

}

Vector3 toRayLibCoord(const Eigen::Vector3d& v)
{
	return { (float)v.x(), (float)v.z(), -(float)v.y() };
}

int main(int argc, char** argv)
{

	// measurements of the platform, change these depending on the design.n
	limb = 200;
	forelimb = 55;
	top_radius = 106.535;
	top_ang = atan(top_radius / 28.0);
	base_radius = 150.0;
	base_ang = atan(base_radius / 45.0);

	fore_ang = pi / 3; // (pi - (2 * pi - (3* base_ang))/3)/2;

	// Camera settings and graphics 
	InitWindow(1280, 720, "Stewart Platform");
	Camera3D cam = {};
	cam.position = { 500, 400, 500 };
	cam.target = { 0, 100, 0 };
	cam.up = { 0, 1, 0 };
	cam.fovy = 45.0f;
	cam.projection = CAMERA_PERSPECTIVE;
	SetTargetFPS(60);
	bool orbit = false;

	// Initializatino of values and printing said values to the terminal
	initStewart();
	calcRotationMatrix(0.0, 0.0, 0.0);
	printRotationMatrix();
	printMotors();
	printPlatformVals();

	// angle chosen to rotate on
	char ang = 'a';

	while (!WindowShouldClose())
	{
		// Camera controls
		if (IsKeyPressed(KEY_SPACE)) orbit = !orbit;
		if (orbit) UpdateCamera(&cam, CAMERA_ORBITAL);
		else UpdateCamera(&cam, CAMERA_PERSPECTIVE);

		// angle of rotation for the platform and steping said angle
		if (IsKeyPressed(KEY_A)) ang = 'a';
		if (IsKeyPressed(KEY_B)) ang = 'b';
		if (IsKeyPressed(KEY_R)) ang = 'r';
		
		if (IsKeyPressed(KEY_EQUAL)) step(ang, 0.1);
		if (IsKeyPressed(KEY_MINUS)) step(ang, -0.1);

		// drawing the graphics for the stewart platform
		BeginDrawing();
		ClearBackground(RAYWHITE);
		BeginMode3D(cam);
			DrawGrid(20, 50.0f);
				for (int i = 0; i < 6; i++)
				{
					Eigen::Vector3d T = top_center + r_matrix * topPoints[i];
					int j = (i + 1) % 6;
					Eigen::Vector3d T2 = top_center + r_matrix * topPoints[j];
					Eigen::Vector3d motor_fore_limb = basePoints[i] + foreLimbs[i];

					// Checking that the forelimbs are the correct length within +- 0.00005 mm
					double forelimb_len = (foreLimbs[i]).norm();
					if (forelimb_len > forelimb - 0.00005 && forelimb_len < forelimb + 0.00005)
					{
						DrawLine3D(toRayLibCoord(basePoints[i]), toRayLibCoord(motor_fore_limb), GREEN);
					}
					else {
						if (checkForeLimb) printf("Forelimb length @ %i \n\tforelimb : %.3f\n\tmotor : %.3f\n", i + 1, forelimb_len, motors[i].theta);
						DrawLine3D(toRayLibCoord(basePoints[i]), toRayLibCoord(motor_fore_limb), RED);
						if (i == 5) checkForeLimb = false;
					}

					// Checking that the limbs are the correct length within +- 0.00005 mm
					double limb_len = (T - motor_fore_limb).norm();
					if (limb_len > limb - 0.00005 && limb_len < limb + 0.00005)
					{
						DrawLine3D(toRayLibCoord(motor_fore_limb), toRayLibCoord(T), GREEN);
					}
					else
					{
						DrawLine3D(toRayLibCoord(motor_fore_limb), toRayLibCoord(T), RED);
						if (checkLimb) printf("Limb length @ %i \n\tlimb : %.3f\n\tb to fl : %.3f\n", i + 1, (T - motor_fore_limb).norm(), (topPoints[i] - motor_fore_limb).norm());
						if (i == 5) checkLimb = false;
					}


					if (i == 5) checkForeLimb = false;
					if (i == 5) checkLimb = false;

					DrawLine3D(toRayLibCoord(basePoints[i]), toRayLibCoord(basePoints[j]), DARKGRAY);	 // lines connecting base plate
					DrawLine3D(toRayLibCoord(T), toRayLibCoord(T2), BLUE);								 // lines connecting top plate

					DrawSphere(toRayLibCoord(basePoints[i]), 4.0f, DARKGRAY);							 // draw base points					
					DrawSphere(toRayLibCoord(T), 4.0f, BLUE);											 // draw top points	
					DrawSphere(toRayLibCoord(motor_fore_limb), 4.0f, DARKGREEN);						 // draw forelimb points
				}
				CloseWindow(); //Raylib handles escape pressing to close the window
		EndMode3D();
		DrawText(TextFormat("alpha : %.3f beta : %.3f rho : %.3f", dAlpha, dBeta, dRho), 10, 10, 20, BLACK);
		EndDrawing();
	}

}