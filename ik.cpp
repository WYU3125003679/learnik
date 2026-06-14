#include <vector>
#include "opencv2/opencv.hpp"

// 关节i	aᵢ（连杆长）	dᵢ（偏距）	αᵢ（扭角）	θᵢ（变量角）
//  1	    0	            d₁	        +90°	   θ₁
//  2	    a₂	          0	           0°	     θ₂
//  3	    a₃	          0	           0°	     θ₃
//  4	    0	          0	        +90°	   θ₄
//  5	    0	            d₅	        –90°	   θ₅
//  6	    0	            d₆	         0°	     θ₆

using namespace std;
using namespace cv;

double a1,a2,a3,a4,a5,a6;
double d1,d2,d3,d4,d5,d6;
double alpha1,alpha2,alpha3,alpha4,alpha5,alpha6;

double pai = acos(-1);

Mat getRotationMatrix_Z(double theta){
    double mat[3][3] = {
        {cos(theta),-sin(theta),0},
        {sin(theta),cos(theta),0},
        {0,0,1},
    };
    return Mat(3,3,CV_64F,mat).clone();
}

Mat getR_0_3(double theta1,double theta2,double theta3){
    auto R23 = getRotationMatrix_Z(theta3);
    auto R12 = getRotationMatrix_Z(theta2);
    auto R01 = getRotationMatrix_Z(theta1);
    Mat Rx90 = (cv::Mat_<double>(3,3)<<1,0,0,0,0,-1,0,1,0);
    // R_0_3 = Rotz(θ1) · Rx(90°) · Rotz(θ2) · Rotz(θ3)
    
    cv::Mat temp1;
    cv::gemm(R12, R23, 1.0, cv::Mat(), 0.0, temp1); 

    cv::Mat temp2;
    cv::gemm(Rx90, temp1, 1.0, cv::Mat(), 0.0, temp2); 

    cv::Mat R03;
    cv::gemm(R01, temp2, 1.0, cv::Mat(), 0.0, R03); 
    
    return R03.clone();
}

void getTheta_4_6(double theta5,double& theta4,double& theta6,Mat R36){
    //当 sinθ₅ ≈ 0（奇异）时，取 θ₄ = 0，θ₆ = atan2(-R₃₆(1,0), R₃₆(0,0))
    if (fabs(sin(theta5)) < 1e-6) {
    theta4 = 0;
    double c5 = R36.at<double>(2,2);  // cosθ5
    theta6 = atan2(-c5 * R36.at<double>(0,1), c5 * R36.at<double>(0,0));
    }
    else{
        //θ₄ = atan2(R₃₆(1,2)/sinθ₅, R₃₆(0,2)/sinθ₅)
        //θ₆ = atan2(R₃₆(2,1)/sinθ₅, -R₃₆(2,0)/sinθ₅)
        double sin_theta5 = sin(theta5);
        theta4 = atan2(R36.at<double>(1,2)/sin_theta5,R36.at<double>(0,2)/sin_theta5);
        theta6 = atan2(R36.at<double>(2,1)/sin_theta5,R36.at<double>(2,0)/sin_theta5);
        return;
    }
}

vector<vector<double>> ik(double x,double y,double z,Mat R_des){
        double theta1,theta13,theta1p,theta1p3,theta13p,theta1p3p;
        double theta132,theta13p2,theta1p32,theta1p3p2;

        theta1 = atan2(y,x);
        theta1p = theta1 + pai;
    
        //(r² + (z – d₁)² – a₂² – a₃²) / (2 a₂ a₃)
        double r = sqrt(x*x+y*y);
        theta13 = acos((r*r+(z-d1)*(z-d1)-a2*a2-a3*a3)/(2*a2*a3));
        theta1p3 = acos((r*r+(z-d1)*(z-d1)-a2*a2-a3*a3)/(2*a2*a3));
        theta13p = -theta13;
        theta1p3p = -theta1p3;


        //θ₂ = atan2(z – d₁, r) – atan2(a₃ sinθ₃, a₂ + a₃ cosθ₃)
        theta132 = atan2(z-d1,r)-atan2(a3*sin(theta13),a2+a3*cos(theta13));
        theta13p2 = atan2(z-d1,r)-atan2(a3*sin(theta13p),a2+a3*cos(theta13p));
        theta1p32 = atan2(z-d1,r)-atan2(a3*sin(theta1p3),a2+a3*cos(theta1p3));
        theta1p3p2 = atan2(z-d1,r)-atan2(a3*sin(theta1p3p),a2+a3*cos(theta1p3p));
        

        //R03
        Mat R03_132 = getR_0_3(theta1,theta132,theta13);
        Mat R03_13p2 = getR_0_3(theta1,theta13p2,theta13p);
        Mat R03_1p32 = getR_0_3(theta1p,theta1p32,theta1p3);
        Mat R03_1p3p2 = getR_0_3(theta1p,theta1p3p2,theta1p3p);

        //R36

        Mat R36_132;
        Mat R36_13p2;
        Mat R36_1p32;
        Mat R36_1p3p2;

        gemm(R03_132,R_des,1.0,Mat(),0.0,R36_132,GEMM_1_T);
        gemm(R03_13p2,R_des,1.0,Mat(),0.0,R36_13p2,GEMM_1_T);
        gemm(R03_1p32,R_des,1.0,Mat(),0.0,R36_1p32,GEMM_1_T);
        gemm(R03_1p3p2,R_des,1.0,Mat(),0.0,R36_1p3p2,GEMM_1_T);

        //θ₅ = atan2(√(R₃₆(0,2)² + R₃₆(1,2)²), R₃₆(2,2))
        double theta1325,theta13p25,theta1p325,theta1p3p25;
        double theta1325p,theta13p25p,theta1p325p,theta1p3p25p;


        double r02_132   = R36_132.at<double>(0, 2);
        double r12_132   = R36_132.at<double>(1, 2);
        double r22_132   = R36_132.at<double>(2, 2);

        double r02_13p2  = R36_13p2.at<double>(0, 2);
        double r12_13p2  = R36_13p2.at<double>(1, 2);
        double r22_13p2  = R36_13p2.at<double>(2, 2);

        double r02_1p32  = R36_1p32.at<double>(0, 2);
        double r12_1p32  = R36_1p32.at<double>(1, 2);
        double r22_1p32  = R36_1p32.at<double>(2, 2);

        double r02_1p3p2 = R36_1p3p2.at<double>(0, 2);
        double r12_1p3p2 = R36_1p3p2.at<double>(1, 2);
        double r22_1p3p2 = R36_1p3p2.at<double>(2, 2);


        // θ₅ = atan2(√(R(0,2)² + R(1,2)²), R(2,2))
        theta1325  = atan2(sqrt(r02_132 * r02_132 + r12_132 * r12_132), r22_132);
        theta13p25 = atan2(sqrt(r02_13p2 * r02_13p2 + r12_13p2 * r12_13p2), r22_13p2);
        theta1p325 = atan2(sqrt(r02_1p32 * r02_1p32 + r12_1p32 * r12_1p32), r22_1p32);
        theta1p3p25= atan2(sqrt(r02_1p3p2 * r02_1p3p2 + r12_1p3p2 * r12_1p3p2), r22_1p3p2);


        // θ₅' = -θ₅
        theta1325p  = -theta1325;
        theta13p25p = -theta13p25;
        theta1p325p = -theta1p325;
        theta1p3p25p = -theta1p3p25;


        // theta4,theta6
        double theta13254,theta1325p4,theta13p254,theta1p3254,theta13p25p4,theta1p325p4,theta1p3p254,theta1p3p25p4;
        double theta13256,theta1325p6,theta13p256,theta1p3256,theta13p25p6,theta1p325p6,theta1p3p256,theta1p3p25p6;

        //getTheta46
        getTheta_4_6(theta1325,theta13254,theta13256,R36_132);
        getTheta_4_6(theta1p325,theta1p3254,theta1p3256,R36_1p32);
        getTheta_4_6(theta13p25,theta13p254,theta13p256,R36_13p2);
        getTheta_4_6(theta1p3p25,theta1p3p254,theta1p3p256,R36_1p3p2);
        getTheta_4_6(theta1325p,theta1325p4,theta1325p6,R36_132);
        getTheta_4_6(theta1p325p,theta1p325p4,theta1p325p6,R36_1p32);
        getTheta_4_6(theta13p25p,theta13p25p4,theta13p25p6,R36_13p2);
        getTheta_4_6(theta1p3p25p,theta1p3p25p4,theta1p3p25p6,R36_1p3p2);


        return{
            {theta1,theta132,theta13,theta13254,theta1325,theta13256},
            {theta1,theta132,theta13,theta1325p4,theta1325p,theta1325p6},
            {theta1,theta13p2,theta13p,theta13p254,theta13p25,theta13p256},
            {theta1,theta13p2,theta13p,theta13p25p4,theta13p25p,theta13p25p6},
            {theta1p,theta1p32,theta1p3,theta1p3254,theta1p325,theta1p3256},
            {theta1p,theta1p32,theta1p3,theta1p325p4,theta1p325p,theta1p325p6},
            {theta1p,theta1p3p2,theta1p3p,theta1p3p254,theta1p3p25,theta1p3p256},
            {theta1p,theta1p3p2,theta1p3p,theta1p3p25p4,theta1p3p25p,theta1p3p25p6}
        };
        


}



int main(){

    return 0;
}