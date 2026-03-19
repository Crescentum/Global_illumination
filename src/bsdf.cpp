#include "rdr/bsdf.h"

#include "rdr/fresnel.h"
#include "rdr/interaction.h"
#include "rdr/math_aliases.h"
#include "rdr/math_utils.h"
#include <cstddef>
#include <cstdlib>

RDR_NAMESPACE_BEGIN

// TODO(HW3):
// BEGIN: TEMPLATE CODE
// // In the last assignment, you need to implement the a perfect refraction
// // Material, which is not governed by Fresnel equations, therefore, non
// // physical.
// // In this assignment, you are going to implement a physical Glass Material
// // See FresnelSpecular class below.
// END: TEMPLATE CODE

static Vec3f obtainOrientedNormal(
    const SurfaceInteraction &interaction, bool twosided) {
  AssertAllValid(interaction.shading.n);
  AssertAllNormalized(interaction.shading.n);
  return twosided && interaction.cosThetaO() < 0 ? -interaction.shading.n
                                                 : interaction.shading.n;
}

/* ===================================================================== *
 *
 * IdealDiffusion
 *
 * ===================================================================== */

void IdealDiffusion::crossConfiguration(
    const CrossConfigurationContext &context) {
  auto texture_name = properties.getProperty<std::string>("texture_name");
  auto texture_ptr  = context.textures.find(texture_name);
  if (texture_ptr != context.textures.end()) {
    texture = texture_ptr->second;
  } else {
    Exception_("Texture [ {} ] not found", texture_name);
  }

  clearProperties();
}

Vec3f IdealDiffusion::evaluate(SurfaceInteraction &interaction) const {
  const Vec3f normal = obtainOrientedNormal(interaction, twosided);
  if (Dot(interaction.wi, normal) < 0 || Dot(interaction.wo, normal) < 0)
    return {0, 0, 0};
  return texture->evaluate(interaction) * INV_PI;
}

Float IdealDiffusion::pdf(SurfaceInteraction &interaction) const {
  // TODO(HW4): Compute the ideal diffuse PDF
  //
  // You can extract normal from ObtainOrientedNormal function above.
  // And the incoming direction is stored in interaction.wi
  //
  // BEGIN: TEMPLATE CODE
  const Vec3f normal = obtainOrientedNormal(interaction, twosided);

  Float cos_theta = Dot(interaction.wi,normal);

  if (cos_theta <= 0) return 0.0F;

  return cos_theta * INV_PI;
  // END: TEMPLATE CODE
}

Vec3f IdealDiffusion::sample(
    SurfaceInteraction &interaction, Sampler &sampler, Float *out_pdf) const {
  // TODO(HW4): Sample the ideal diffuse BSDF
  //
  // You can transform the sampled local direction to world space by
  //
  //  Frame::LocalToWorld(...) function.
  //
  // You need to set interaction.wi to the sampled direction, pdf to out_pdf
  // and return the evaluated BSDF value.
  //
  // BEGIN: TEMPLATE CODE
  const Vec3f normal = obtainOrientedNormal(interaction, twosided);
  
  Frame frame(normal);
  
  Vec3f local_wi = CosineSampleHemisphere(sampler.get2D());
  
  interaction.wi = frame.LocalToWorld(local_wi);
  
  Float cos_theta = local_wi.z;
  Float pdf_value = cos_theta * INV_PI;
  
  if (out_pdf != nullptr) {
    *out_pdf = pdf_value;
  }
  return evaluate(interaction);
  // END: TEMPLATE CODE
}

/// return whether the bsdf is perfect transparent or perfect reflection
bool IdealDiffusion::isDelta() const {
  return false;
}

/* ===================================================================== *
 *
 * FresnelSpecular
 *
 * ===================================================================== */

Glass::Glass(const Properties &props)
    : R(props.getProperty<Vec3f>("R", Vec3f(1.0))),
      T(props.getProperty<Vec3f>("T", Vec3f(1.0))),
      eta(props.getProperty<Float>("eta", 1.5F)),
      BSDF(props) {}

Vec3f Glass::evaluate(SurfaceInteraction &) const {
  // Since this is a delta distribution, it has no contribution to the queried
  // direction
  return {0.0, 0.0, 0.0};
}

Float Glass::pdf(SurfaceInteraction &) const {
  return 0;
}

Vec3f Glass::sample(
    SurfaceInteraction &interaction, Sampler &sampler, Float *pdf) const {
  // TODO(HW4): implement Glass BSDF sampling
  //
  // Note that the probability of reflection and refraction are determined by
  // the relative index of refraction (eta) and the incident angle, see Fresnel
  // equations.
  //
  // And the values stored in `R` and `T` is just a scaling factor for the
  // reflected and refracted light, not the probability.
  //
  // BEGIN: TEMPLATE CODE
  Vec3f normal = interaction.shading.n;
  Float cos_theta = Dot(interaction.wo, normal);
  bool enter = cos_theta > 0;
  if(!enter){
    normal = -normal;
    cos_theta = -cos_theta;
  }

  Float eta_i = enter ? 1.0F : eta;
  Float eta_t = enter ? eta : 1.0F;
  Float eta_ratio = eta_i / eta_t;

  Vec3f wt;
  bool can_refract = Refract(interaction.wo, normal, eta_ratio, wt);

  Float Fr = FresnelDielectric(cos_theta, eta_i, eta_t);

  Float random_sample = sampler.get1D();
  if(random_sample < Fr || !can_refract){
    interaction.wi = Reflect(interaction.wo, normal);
    if(pdf != nullptr) *pdf = Fr;
    
    Float cos_theta_i = std::abs(Dot(interaction.wi, normal));
    if(cos_theta_i < EPS) return Vec3f(0.0F);
    
    return R * Fr / cos_theta_i;
  } else {
    interaction.wi = wt;
    if(pdf != nullptr) *pdf = 1.0F - Fr;
    
    Float cos_theta_i = std::abs(Dot(interaction.wi, normal));
    if(cos_theta_i < EPS) return Vec3f(0.0F);
    
    Float scale = eta_ratio * eta_ratio;
    return T * (1.0F - Fr) * scale / cos_theta_i;
  }
  // END: TEMPLATE CODE
}

bool Glass::isDelta() const {
  return true;
}

/* ===================================================================== *
 *
 * MicrofacetReflection
 *
 * ===================================================================== */

void MicrofacetReflection::crossConfiguration(
    const CrossConfigurationContext &context) {
  auto texture_name = properties.getProperty<std::string>("texture_name");
  auto texture_ptr  = context.textures.find(texture_name);
  if (texture_ptr != context.textures.end()) {
    R = texture_ptr->second;
  } else {
    Exception_("Texture {} not found", texture_name);
  }

  clearProperties();
}

MicrofacetReflection::MicrofacetReflection(const Properties &props)
    : k(props.getProperty<Vec3f>("k", Vec3f(1.0))),
      etaI(props.getProperty<Vec3f>("etaI", Vec3f(1.0F))),
      etaT(props.getProperty<Vec3f>("etaT", Vec3f(1.0F))),
      dist(props.getProperty<Float>("alpha_x", 0.1),
          props.getProperty<Float>("alpha_y", 0.1)),
      BSDF(props) {}

Vec3f MicrofacetReflection::evaluate(SurfaceInteraction &interaction) const {
  // TODO(HW4): Bonus, implement Microfacet Reflection evaluation
  // BEGIN: TEMPLATE CODE
  Vec3f wo = interaction.wo;
  Vec3f wi = interaction.wi;
  Vec3f normal = interaction.shading.n;

  Frame frame(normal);
  Vec3f wo_local = frame.WorldToLocal(wo);
  Vec3f wi_local = frame.WorldToLocal(wi);

  Float cos_theta_o =  wo_local.z;
  Float cos_theta_i =  wi_local.z;

  if(cos_theta_o < EPS || cos_theta_i < EPS){
    return Vec3f(0.0F);
  }

  Vec3f wh_local = Normalize(wo_local + wi_local);
  if(wh_local.z <= 0) return Vec3f(0.0F);

  Vec3f F = FresnelConductor(Dot(wo_local, wh_local), etaI, etaT, k);
  Float D = dist.D(wh_local);
  Float G = dist.G(wo_local, wi_local);

  Vec3f result =  F * D * G / (4.0F * cos_theta_o * cos_theta_i);
  if (!IsAllValid(result)) {
    return Vec3f(0.0F);
  }
  return result;
  // END: TEMPLATE CODE
}

Float MicrofacetReflection::pdf(SurfaceInteraction &interaction) const {
  // TODO(HW4): Bonus, implement Microfacet Reflection PDF computation
  // BEGIN: TEMPLATE CODE
  Vec3f wo = interaction.wo;
  Vec3f wi = interaction.wi;
  Vec3f normal = interaction.shading.n;
  
  Frame frame(normal);
  Vec3f wo_local = frame.WorldToLocal(wo);
  Vec3f wi_local = frame.WorldToLocal(wi);
  
  Float cos_theta_o = wo_local.z;
  Float cos_theta_i = wi_local.z;
  
  if (cos_theta_o <= 0 || cos_theta_i <= 0) {
    return 0.0F;
  }
  
  Vec3f wh_local = Normalize(wo_local + wi_local);
  if (wh_local.z <= 0) {
    return 0.0F;
  }

  Float pdf_wh = dist.pdf(wo_local, wh_local);

  Float wo_dot_wh = Dot(wo_local, wh_local);
  if(std::abs(wo_dot_wh) <= EPS) return 0.0F;

  return pdf_wh /  (4.0F * std::abs(wo_dot_wh));
  // END: TEMPLATE CODE
}

Vec3f MicrofacetReflection::sample(
    SurfaceInteraction &interaction, Sampler &sampler, Float *pdf_in) const {
  Vec3f wo = interaction.wo;
  Vec3f normal = interaction.shading.n;
  
  Frame frame(normal);
  Vec3f wo_local = frame.WorldToLocal(wo);
  
  Float cos_theta_o = wo_local.z;
  if (cos_theta_o <= 0) {
    if (pdf_in) *pdf_in = 0.0F;
    return Vec3f(0.0F);
  }
  Vec3f wh_local = dist.sampleWh(wo_local, sampler.get2D());
  
  Vec3f wi_local = Reflect(wo_local, wh_local);
  
  if (wi_local.z <= 0) {
    if (pdf_in) *pdf_in = 0.0F;
    return Vec3f(0.0F);
  }
  
  interaction.wi = frame.LocalToWorld(wi_local);
  
  if (pdf_in) {
    Float pdf_wh = dist.pdf(wo_local, wh_local);
    Float wo_dot_wh = Dot(wo_local, wh_local);
    if (std::abs(wo_dot_wh) <= EPS) {
      *pdf_in = 0.0F;
      return Vec3f(0.0F);
    }
    *pdf_in = pdf_wh / (4.0F * std::abs(wo_dot_wh));
  }
  return evaluate(interaction);
}

bool MicrofacetReflection::isDelta() const {
  return false;
}


RoughPlastic::RoughPlastic(const Properties &props)
    : specular(props.getProperty<Vec3f>("specular", Vec3f(1.0F))),
      eta(props.getProperty<Float>("eta", 1.5F)),
      dist(props.getProperty<Float>("alpha", 0.1F)),
      BSDF(props) {}

void RoughPlastic::crossConfiguration(
    const CrossConfigurationContext &context) {
  auto texture_name = properties.getProperty<std::string>("texture_name");
  auto texture_ptr  = context.textures.find(texture_name);
  if (texture_ptr != context.textures.end()) {
    diffuse = texture_ptr->second;
  } else {
    Exception_("Texture {} not found", texture_name);
  }
  clearProperties();
}

Vec3f RoughPlastic::evaluate(SurfaceInteraction &interaction) const {
  Vec3f wo = interaction.wo;
  Vec3f wi = interaction.wi;
  Vec3f normal = interaction.shading.n;

  Frame frame(normal);
  Vec3f wo_local = frame.WorldToLocal(wo);
  Vec3f wi_local = frame.WorldToLocal(wi);

  Float cos_theta_o = wo_local.z;
  Float cos_theta_i = wi_local.z;

  if (cos_theta_o <= 0 || cos_theta_i <= 0) {
    return Vec3f(0.0F);
  }

  Vec3f result(0.0F);

  // Diffuse term with Fresnel attenuation
  Float Fo = FresnelDielectric(cos_theta_o, 1.0F, eta);
  Float Fi = FresnelDielectric(cos_theta_i, 1.0F, eta);
  Vec3f Kd = diffuse->evaluate(interaction);
  Vec3f diffuse_term = Kd * INV_PI * (1.0F - Fo) * (1.0F - Fi);

  // Specular term (Microfacet)
  Vec3f wh_local = Normalize(wo_local + wi_local);
  if (wh_local.z > 0) {
    Float F = FresnelDielectric(Dot(wo_local, wh_local), 1.0F, eta);
    Float D = dist.D(wh_local);
    Float G = dist.G(wo_local, wi_local);
    Vec3f specular_term = specular * F * D * G / (4.0F * cos_theta_o * cos_theta_i);
    
    if (IsAllValid(specular_term)) {
      result = result + specular_term;
    }
  }

  result = result + diffuse_term;

  if (!IsAllValid(result)) {
    return Vec3f(0.0F);
  }
  return result;
}

Float RoughPlastic::pdf(SurfaceInteraction &interaction) const {
  Frame frame(interaction.shading.n);
  Vec3f wo_local = frame.WorldToLocal(interaction.wo);
  Vec3f wi_local = frame.WorldToLocal(interaction.wi);

  if (wo_local.z <= 0 || wi_local.z <= 0) {
    return 0.0F;
  }

  // Diffuse PDF (cosine weighted)
  Float diffuse_pdf = wi_local.z * INV_PI;

  // Specular PDF
  Float specular_pdf = 0.0F;
  Vec3f wh_local = Normalize(wo_local + wi_local);
  if (wh_local.z > 0) {
    Float pdf_wh = dist.pdf(wo_local, wh_local);
    Float wo_dot_wh = Dot(wo_local, wh_local);
    if (std::abs(wo_dot_wh) > EPS) {
      specular_pdf = pdf_wh / (4.0F * std::abs(wo_dot_wh));
    }
  }

  Float R0 = pow((eta - 1.0F) / (eta + 1.0F), 2.0F);
  Float F_avg = R0 + (1.0F - R0) / 21.0F;

  return F_avg * specular_pdf + (1.0F - F_avg) * diffuse_pdf;
}

Vec3f RoughPlastic::sample(
    SurfaceInteraction &interaction, Sampler &sampler, Float *pdf_out) const {
  Frame frame(interaction.shading.n);
  Vec3f wo_local = frame.WorldToLocal(interaction.wo);

  if (wo_local.z <= 0) {
    if (pdf_out) *pdf_out = 0.0F;
    return Vec3f(0.0F);
  }

  Float R0 = pow((eta - 1.0F) / (eta + 1.0F), 2.0F);
  Float F_avg = R0 + (1.0F - R0) / 21.0F;

  Vec3f wi_local;
  if (sampler.get1D() < F_avg) {
    Vec3f wh_local = dist.sampleWh(wo_local, sampler.get2D());
    wi_local = Reflect(wo_local, wh_local);
  } else {
    wi_local = CosineSampleHemisphere(sampler.get2D());
  }

  if (wi_local.z <= 0) {
    if (pdf_out) *pdf_out = 0.0F;
    return Vec3f(0.0F);
  }

  interaction.wi = frame.LocalToWorld(wi_local);

  if (pdf_out) {
    *pdf_out = pdf(interaction);
  }

  return evaluate(interaction);
}

bool RoughPlastic::isDelta() const {
  return false;
}
RDR_NAMESPACE_END
