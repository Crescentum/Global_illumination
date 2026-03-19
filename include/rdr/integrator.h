/**
 * @file integrator.h
 * @author ShanghaiTech CS171 TAs
 * @brief The CORE part of any renderer. Perform Monte Carlo integration on path
 * space. Our integrator is designed for teaching purpose.
 * @version 0.1
 * @date 2023-04-13
 *
 * @copyright Copyright (c) 2023
 *
 */
#ifndef __INTEGRATOR_H__
#define __INTEGRATOR_H__

#include "rdr/interaction.h"
#include "rdr/path.h"

RDR_NAMESPACE_BEGIN

class Integrator : public ConfigurableObject {
public:
  Integrator(const Properties &props) : ConfigurableObject(props) {}

  virtual void render(ref<Camera> camera, ref<Scene> scene) = 0;
  std::string toString() const override                     = 0;
};

/// Retained for debugging
class PathIntegrator : public Integrator {
public:
  PathIntegrator(const Properties &props)
      : Integrator(props),
        max_depth(props.getProperty<int>("max_depth", 12)),
        spp(props.getProperty<int>("spp", 32)),
        rr_threshold(props.getProperty<Float>("rr_threshold", 0.1_F)) {}

  /// @see Integrator::render
  void render(ref<Camera> camera, ref<Scene> scene) override;

  /**
   * @brief The core function of path tracing. Perform Monte Carlo integration
   * given a ray, estimate the radiance as definition.
   */
  virtual Vec3f Li(  // NOLINT
      ref<Scene> scene, DifferentialRay &ray, Sampler &sampler) const;

  std::string toString() const override {
    std::ostringstream ss;
    ss << "PathIntegrator[\n"
       << format("  max_depth    = {}\n", max_depth)
       << format("  spp         = {}\n", spp)
       << format("  rr_threshold = {}\n", rr_threshold) << "]";
    return ss.str();
  }

protected:
  Vec3f directLighting(ref<Scene> scene, SurfaceInteraction &interaction,
      Sampler &sampler) const;

  int max_depth, spp;
  Float rr_threshold;
};

// CObject Registration
RDR_REGISTER_CLASS(PathIntegrator)

RDR_NAMESPACE_END

#endif
