#include <iostream>
#include <vector>
#include <algorithm>
#include <cmath>
#include <sstream>
#include <fstream>
#include "vec.h"

#define STB_IMAGE_WRITE_IMPLEMENTATION
#include "stb_image_write.h"

#define STB_IMAGE_IMPLEMENTATION
#include "stb_image.h"

int resolution = 128; // resolution matters!
int channel = 3;

float SafeDiv(float numer, float denom)
{
    return (numer != denom) ? numer / denom : 1;
}

Vec2f Hammersley(uint32_t i, uint32_t N) {
    uint32_t bits = (i << 16u) | (i >> 16u);
    bits = ((bits & 0x55555555u) << 1u) | ((bits & 0xAAAAAAAAu) >> 1u);
    bits = ((bits & 0x33333333u) << 2u) | ((bits & 0xCCCCCCCCu) >> 2u);
    bits = ((bits & 0x0F0F0F0Fu) << 4u) | ((bits & 0xF0F0F0F0u) >> 4u);
    bits = ((bits & 0x00FF00FFu) << 8u) | ((bits & 0xFF00FF00u) >> 8u);
    float rdi = float(bits) * 2.3283064365386963e-10;
    return {float(i) / float(N), rdi};
}

Vec3f CosineSampleHemisphere(Vec2f Xi){
    float phi = 2 * PI * Xi.y;
	float cosTheta = sqrt(1 - Xi.x);
	float sinTheta = sqrt( Xi.x );
	// float sinTheta = sqrt( 1 - cosTheta * cosTheta );

    Vec3f H = Vec3f(sinTheta * cos(phi), sinTheta * sin(phi), cosTheta);
    return H;
}

Vec3f ImportanceSampleGGX(Vec2f Xi, Vec3f N, float roughness) {
    float a = roughness * roughness; // perceptual roughness to roughness
    float a2 = a * a;

    float phi = 2 * PI * Xi.y;
	float cosTheta = sqrt( SafeDiv((1 - Xi.x), ( 1 + (a2 - 1) * Xi.x )) );
	float sinTheta = sqrt( 1 - cosTheta * cosTheta );

    Vec3f H = Vec3f(sinTheta * cos(phi), sinTheta * sin(phi), cosTheta);
    return H;
}

// Appoximation of joint Smith term for GGX
// [Heitz 2014, "Understanding the Masking-Shadowing Function in Microfacet-Based BRDFs"]
float Vis_SmithJointApprox( float a2, float NoV, float NoL )
{
	float a = sqrt(a2);
	float Vis_SmithV = NoL * ( NoV * ( 1 - a ) + a );
	float Vis_SmithL = NoV * ( NoL * ( 1 - a ) + a );
	return 0.5f / ( Vis_SmithV + Vis_SmithL );
}

float V_SmithJointGGX(float NoL, float NoV, float roughness)
{
    float a = roughness*roughness;
    float a2 = a*a;

    float lambdaV = NoL * sqrt((-NoV * a2 + NoV) * NoV + a2);;
    float lambdaL = NoV * sqrt((-NoL * a2 + NoL) * NoL + a2);
    return 0.5 / (lambdaV + lambdaL);
}

Vec3f IntegrateBRDF(Vec3f V, float roughness, float NdotV) {
    float A = 0; // GGX Specular DFGTerm1
    float B = 0; // GGX Specular DFGTerm2
    float C = 0; // Burley Diffuse DFGTerm

    Vec3f N = Vec3f(0.0, 0.0, 1.0); // macro surface normal (in tangent space)

    const int sample_count = 1024; // sample count matters
    for (int i = 0; i < sample_count; i++) 
    {
        Vec2f Xi = Hammersley(i, sample_count);

        // Integrate Disney GGX DFG
        {
            Vec3f H = ImportanceSampleGGX(Xi, N, roughness);
            Vec3f L = normalize(H * 2.0f * dot(V, H) - V);

            float NoL = std::max(L.z, 0.0f);
            float NoH = std::max(H.z, 0.0f);
            float VoH = std::max(dot(V, H), 0.0f);
            float NoV = std::max(V.z, 0.0f);

            if( NoL > 0.0f ){ // only integrate positive side
                float a = roughness * roughness;
                float a2 = a*a;

                // float Vis = Vis_SmithJointApprox( a2, NoV, NoL ); // UE5
                float Vis = V_SmithJointGGX(NoL, NoV, roughness); // Unity HDRP
                float NoL_Vis_PDF = NoL * Vis * (4 * VoH / NoH);

                // multi-scatter for energy compensation
                float Fc = pow(1.0f - VoH, 5.0f);
                A += NoL_Vis_PDF * Fc;
                B += NoL_Vis_PDF;
            }
        }
        // Integrate Burley DFG
        {
            Vec3f L = CosineSampleHemisphere( Xi );
			Vec3f H = normalize(V + L);

			float NoL = std::max(L.z, 0.0f);
            if (NoL > 0.0f){
                float NoH = std::max(H.z, 0.0f);
                float VoH = std::max(dot(V, H), 0.0f);
                float NoV = std::max(V.z, 0.0f);

                float FD90 = 0.5 + ( 2 * VoH * VoH ) * roughness;  
                float FdV = 1 + (FD90 - 1) * pow( 1 - NoV, 5 );  
                float FdL = 1 + (FD90 - 1) * pow( 1 - NoL, 5 );  
                // C += ( FdV * FdL / 1.03571 );
                C += ( FdV * FdL * 0.96385 );
            }
        }
    }
    C = std::max(C/sample_count - 0.5f, 0.0f); // if do not clamp, pixel value will overflow
    return Vec3f( A/sample_count, B/sample_count, C );
}

int main() {
    uint8_t data[resolution * resolution * 3];
    float step = 1.0 / resolution;
    Vec3f dfg = Vec3f(0.0);
    for (int i = 0; i < resolution; i++) 
    {
        float coordLUTv = step * (static_cast<float>(i) + 0.5f);
        float roughness = coordLUTv; // roughness is V axis
        for (int j = 0; j < resolution; j++) 
        {
            float coordLUTu = step * (static_cast<float>(j) + 0.5f);
            float NdotV = coordLUTu * coordLUTu; // NdotV is U axis
            Vec3f V = Vec3f(std::sqrt(1.f - NdotV * NdotV), 0.f, NdotV);

            dfg = IntegrateBRDF(V, roughness, NdotV);
            data[(i * resolution + j) * 3 + 0] = uint8_t(dfg.x * 255.0);
            data[(i * resolution + j) * 3 + 1] = uint8_t(dfg.y * 255.0);
            data[(i * resolution + j) * 3 + 2] = uint8_t(dfg.z * 255.0);
        }
    }
    // stbi_flip_vertically_on_write(true);
    stbi_write_png("preIntegratedBRDFLUT.png", resolution, resolution, channel, data, 0);
    std::cout << "Finished precomputed!" << std::endl;
    return 0;
}