#include "rdr/integrator.h"

#include <omp.h>
#include <set>
#include <iostream>
#include "rdr/bsdf.h"
#include "rdr/camera.h"
#include "rdr/film.h"
#include "rdr/halton.h"
#include "rdr/interaction.h"
#include "rdr/light.h"
#include "rdr/math_aliases.h"
#include "rdr/math_utils.h"
#include "rdr/properties.h"
#include "rdr/ray.h"
#include "rdr/scene.h"
#include "rdr/sdtree.h"

RDR_NAMESPACE_BEGIN

// TODO(HW3):
//
// In the homework 3, we implemented a simple path tracer that only
// handles direct illumination from light sources. In this homework, you need to
// extend it to a full path tracer that can handle global illumination with
// multiple bounces.
//
// This TODO here is to remind you we will upgrade IntersectionTestIntegrator
// into the following full-featured PathIntegrator.

void PathIntegrator::render(ref<Camera> camera, ref<Scene> scene) {
  // Statistics
  std::atomic<int> cnt = 0;

  const Vec2i &resolution = camera->getFilm()->getResolution();

#pragma omp parallel for schedule(dynamic)
  for (int dx = 0; dx < resolution.x; dx++) {
    ++cnt;
    if (cnt % (resolution.x / 10) == 0)
      Info_("Rendering: {:.02f}%", cnt * 100.0 / resolution.x);

    // Create a thread-local (possibly) sampler
    // You can use Halton Sampler to increase the convergence rate
    
    HaltonSampler sampler;
    // Sampler sampler;
    sampler.setSeed(dx);
    for (int dy = 0; dy < resolution.y; dy++) {
      sampler.setPixelIndex2D(Vec2i(dx, dy));

      for (int sample = 0; sample < spp; sample++) {
        // TODO(HW4): generate #spp rays for each pixel and use Monte Carlo
        // integration to compute radiance.
        //
        // You need to migrate your code from HW3 here.
        //
        // BEGIN: TEMPLATE CODE
        sampler.resetAfterIteration();
        const Vec2f &pixel_sample = sampler.getPixelSample();

        auto ray = camera -> generateDifferentialRay(pixel_sample.x, pixel_sample.y);

        assert(pixel_sample.x >= dx && pixel_sample.x <= dx + 1);
        assert(pixel_sample.y >= dy && pixel_sample.y <= dy + 1);
        const Vec3f &L = Li(scene, ray, sampler);
        camera->getFilm()->commitSample(pixel_sample, L);
        // END: TEMPLATE CODE
      }
    }
  }
}

Vec3f PathIntegrator::Li(
    ref<Scene> scene, DifferentialRay &ray, Sampler &sampler) const {
  Vec3f L(0.0), beta(1.0);
  bool is_delta = false;
  for (int i = 0; i < max_depth; ++i) {
    SurfaceInteraction interaction;
    bool intersected = scene->intersect(ray, interaction);

    // if (intersected) ray.t_max = interaction.dist;

    if (Norm(beta) < EPS) break;
    // terminate ray if too dim

    // If the ray directly/deterministically hit the light source, or missed all
    // geometry we directly evaluate the series because it has no more bounces
    if (!intersected) {
      if (scene->hasInfiniteLight() && (i == 0 || is_delta)) {
        const auto &inf_light      = scene->getInfiniteLight();
        const Vec3f wo             = Normalize(-ray.direction);
        SurfaceInteraction i_light = inf_light->sampleFromOutgoingDirection(wo);
        L += beta * inf_light->Le(i_light, wo);
      }
      break;
    }
    if (interaction.isLight()) {
      if ((i == 0 || is_delta) && interaction.light != nullptr)
        L += beta * interaction.light->Le(interaction, -ray.direction);
      break;
    }

    // Construct the ray with incremental ray construction algorithm

    // Extended the ray with ray towards the light source,
    // Call directLighting and accmulate on the series sum
    interaction.wo = -ray.direction;
    L += beta * directLighting(scene, interaction, sampler);
    auto bsdf = interaction.bsdf;
    if (bsdf == nullptr) break;

    // Extend the path with BSDF sampling, and integrating
    // russian roulette.
    //
    // You need to do the following steps:
    //
    // 1. Sample the BSDF to get the new direction (stored in the
    // `interaction`), `pdf` and the BSDF value `f`.
    // 2. Update the beta value with the sampled f, pdf and the cosine term.
    // 3. Perform Russian Roulette to possibly terminate the path.

    // TODO(HW4): sample the BSDF and update beta
    // BEGIN: TEMPLATE CODE
    Float pdf = 0.0F;
    Vec3f f(0.0F);
    f = bsdf->sample(interaction,sampler, &pdf);

    if (std::abs(pdf) < EPS) break;
    if (Norm(f) < EPS) break;
    is_delta = bsdf->isDelta();  // update is_delta

    // TODO(HW4): update beta and perform the russian roulette
    //
    // You should check that the pdf is defined on either the solid angle or
    // the area measure, by checking `interaction.measure` is
    // `EMeasure::ESolidAngle` or `EMeasure::EArea`, or thinking the sample
    // implementation of the BSDF.
    //
    // You can use `toPdfMeasure` function to convert between different measures
    // and use the correct geometric term.
    //
    // The rr_threshold is defined in the integrator class as a member, and can
    // be interpreted as 1 - continuation probability.
    //
    // BEGIN: TEMPLATE CODE
    Float cos_theta = Dot(interaction.wi, interaction.normal);

    beta *= f * std::abs(cos_theta) /pdf;

    if(i >= 3){
      Float prob = std::min(0.95F, Norm(beta));
      if(prob < rr_threshold) break;
      if(sampler.get1D() > prob) break;

      beta = beta / prob;
    }
    // END: TEMPLATE CODE

    // Spawn a new ray
    ray = DifferentialRay(interaction.p, Normalize(interaction.wi));
  }

  return L;
}

// Vec3f PathIntegrator::directLighting(
//     ref<Scene> scene, SurfaceInteraction &interaction, Sampler &sampler) const {
//   Vec3f L(0.0);
//   if (scene->getLights().empty()) return L;

//   // Sampling from the light distribution
//   SurfaceInteraction light_interaction =
//       scene->sampleEmitterDirect(interaction, sampler);
//   const Light *light = light_interaction.light;
//   if (light == nullptr) return L;

//   Float lightPdf = light_interaction.pdf;
//   if (lightPdf < EPS) return L;

//   Vec3f l                = light_interaction.p - interaction.p;
//   Float distance_squared = SquareNorm(l);
//   if (distance_squared < EPS) return L;
//   Vec3f wi         = Normalize(l);
//   interaction.wi   = wi;
//   const BSDF *brdf = interaction.bsdf;
//   if (brdf == nullptr) return L;

//   Vec3f f = max(Dot(wi, interaction.normal), 0) * brdf->evaluate(interaction);
//   if (Norm(f) < EPS) return L;

//   Vec3f Li = light->Le(light_interaction, -wi);
//   if (Norm(Li) < EPS) return L;

//   // TODO(HW4): compute the last factors in each terms of the series.
//   //
//   // You need to convert the pdf to the correct measure if necessary,
//   // and perform the visibility test (shadow ray).
//   //
//   // You may find the following members of `light_interaction` useful:
//   // - light_interaction.measure: the measure that the pdf is defined on.
//   // - light_interaction.normal: the normal at the light source.
//   // - light_interaction.p: the position at the light source.
//   // - wi: the direction from the interaction point to the light source.
//   // - l: the vector from the interaction point to the light source.
//   //
//   // You can use `interaction.spawnRayTo(light_interaction)` and
//   // `scene->isBlocked(shadowRay))` to test if the light is visible from the
//   // interaction point.
//   //
//   // BEGIN: TEMPLATE CODE
//   Float pdf_soild_angle = lightPdf;

//   if(light_interaction.measure == EMeasure::EArea){
//     Float cos_theta_light = std::abs(Dot(-wi, light_interaction.normal));

//     if(cos_theta_light > EPS){
//       pdf_soild_angle = lightPdf * distance_squared / cos_theta_light;
//     }else{
//       return Vec3f(0.0F);
//     }
//   }

//   Ray shadow = interaction.spawnRayTo(light_interaction);
//   if(scene -> isBlocked(shadow)) return Vec3f(0.0F);

//   L = f * Li / pdf_soild_angle;
//   // END: TEMPLATE CODE

//   // The L you returned should be compatible with its usage in Li()
//   return L;
// }
Vec3f PathIntegrator::directLighting(ref<Scene> scene, SurfaceInteraction &interaction,
 Sampler &sampler) const{
  Vec3f L(0.0);
  if (scene->getLights().empty()) return L;

  const BSDF *bsdf = interaction.bsdf;
  if (bsdf == nullptr) return L;
{ 
    SurfaceInteraction light_interaction =
        scene->sampleEmitterDirect(interaction, sampler);
    const Light *light = light_interaction.light;

    if (light != nullptr && light_interaction.pdf > EPS) {
      Vec3f l = light_interaction.p - interaction.p;
      Float distance_squared = SquareNorm(l);
      
      if (distance_squared > EPS) {
        Vec3f wi = Normalize(l);
        
        Float cos_theta = std::max(Dot(wi, interaction.shading.n),0.0F);
        if (cos_theta > EPS) {
          SurfaceInteraction tempInteraction = interaction;
          tempInteraction.wi = wi;

          Vec3f f = bsdf->evaluate(tempInteraction);

          if (Norm(f) > EPS) {
            Vec3f Li = light->Le(light_interaction, -wi);

            if (Norm(Li) > EPS) {
              // 转换 PDF 到 solid angle measure
              Float lightPdf_sa = light_interaction.pdf;
              if (light_interaction.measure == EMeasure::EArea) {
                Float cos_theta_light = std::abs(Dot(-wi, light_interaction.normal));
                if (cos_theta_light > EPS) {
                  lightPdf_sa = light_interaction.pdf * distance_squared / cos_theta_light;
                } else {
                  lightPdf_sa = 0.0F;
                }
              }

              if (lightPdf_sa > EPS) {
                // Shadow test
                Ray shadow = interaction.spawnRayTo(light_interaction);
                if (!scene->isBlocked(shadow)) {
                  Float bsdfPdf = 0.0F;
                  if (!bsdf->isDelta()) {
                    bsdfPdf = bsdf->pdf(tempInteraction);
                  }

                // MIS weight
                Float mis_weight = PowerHeuristic(lightPdf_sa, bsdfPdf);
                L += mis_weight * f * Li * cos_theta / lightPdf_sa;
              }
            }
          }
        }
      }
    }
}
if (!bsdf->isDelta()) {
    SurfaceInteraction bsdf_interaction = interaction;
    Float bsdfPdf = 0.0F;
    Vec3f f = bsdf->sample(bsdf_interaction, sampler, &bsdfPdf);

    if (bsdfPdf > EPS && Norm(f) > EPS) {
      Float cos_theta = std::max(Dot(bsdf_interaction.wi, interaction.shading.n),0.0F);
      if (cos_theta > EPS) {

      Ray bsdf_ray = interaction.spawnRay(bsdf_interaction.wi);
      SurfaceInteraction light_isect;
      
      if (scene->intersect(bsdf_ray, light_isect)) {
        if (light_isect.isLight()) {
          const Light *hit_light = light_isect.light;
          Vec3f Li = hit_light->Le(light_isect, -bsdf_interaction.wi);

          if (Norm(Li) > EPS) {
            // 计算光源 PDF
            Float lightPdf_area = hit_light->pdf(light_isect);
            Vec3f l = light_isect.p - interaction.p;
            Float distance_squared = SquareNorm(l);
            Float cos_theta_light = std::abs(Dot(-bsdf_interaction.wi, light_isect.normal));
            
            Float lightPdf_sa = 0.0F;
            if (cos_theta_light > EPS && distance_squared > EPS) {
              lightPdf_sa = lightPdf_area * distance_squared / cos_theta_light;
              lightPdf_sa *= scene->pdfEmitterDiscrete(light_isect);
            }
            
            Float mis_weight = 1.0F;
            if (lightPdf_sa > EPS) {
              mis_weight = PowerHeuristic(bsdfPdf, lightPdf_sa);
            }
             L += mis_weight * f * cos_theta * Li / bsdfPdf;
          }
        }
    }
  } else if (scene->hasInfiniteLight()) {
        // 处理环境光
        const auto &inf_light = scene->getInfiniteLight();
        Vec3f wo_light = bsdf_interaction.wi;
        SurfaceInteraction inf_isect = 
            inf_light->sampleFromOutgoingDirection(wo_light);
        Vec3f Li = inf_light->Le(inf_isect, wo_light);

        if (Norm(Li) > EPS) {
          Float lightPdf = inf_light->pdfDirection(interaction, bsdf_interaction.wi);
          lightPdf *= scene->pdfEmitterDiscrete(inf_isect);
          Float mis_weight = 1.0F;
            if (lightPdf > EPS) {
              mis_weight = PowerHeuristic(bsdfPdf, lightPdf);
            }
            
            L += mis_weight * f * Li * cos_theta / bsdfPdf;
        }
      }
    }
  }
}
  return L;
}
RDR_NAMESPACE_END
