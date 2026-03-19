#include "rdr/bdpt.h"
#include "rdr/guided.h"
#include "rdr/integrator.h"
#include "rdr/photon.h"

RDR_NAMESPACE_BEGIN

RDR_REGISTER_FACTORY(Integrator, [](const Properties &props) -> Integrator * {
  auto type = props.getProperty<std::string>("type", "path");
  if (type == "legacy" || type == "path") {
    return Memory::alloc<PathIntegrator>(props);
  } else {
    Exception_("Integrator type {} not found", type);
  }

  return nullptr;
})

RDR_NAMESPACE_END