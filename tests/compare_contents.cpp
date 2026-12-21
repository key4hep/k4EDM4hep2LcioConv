#include "CompareEDM4hepLCIO.h"
#include "ObjectMapping.h"

#include "podio/ROOTReader.h"

#include "podio/Frame.h"

#include <IOIMPL/LCFactory.h>

#include <iostream>
#include <print>
#include <string_view>

constexpr auto usageMsg = R"(usage: compare-contents lciofile edm4hepfile)";

int main(int argc, char* argv[]) {
  if (argc != 3) {
    std::println(std::cerr, "{}", usageMsg);
    return 1;
  }

  auto lcreader = IOIMPL::LCFactory::getInstance()->createLCReader();
  lcreader->open(argv[1]);

  auto edmreader = podio::ROOTReader();
  edmreader.openFile(argv[2]);

  // loop going over every name of the lcio collection and checking if a
  // collection with the same name exists in the edm file.
  std::println("number of Events {}", edmreader.getEntries("events"));
  for (size_t n = 0; n < edmreader.getEntries("events"); ++n) {
    if (n % 10 == 0) {
      std::println("Event number: {}", n);
    }

    auto lcEvent = lcreader->readNextEvent();
    auto edmEvent = podio::Frame(edmreader.readNextEntry("events"));

    if (!compareEventHeader(lcEvent, &edmEvent)) {
      return 1;
    }

    for (const auto& name : *(lcEvent->getCollectionNames())) {
      const auto lcioColl = lcEvent->getCollection(name);
      // TODO: The Frame needs to improve here in order to get to the type
      // without retrieving the collection
      if (lcioColl->getTypeName() == "LCRelation") {

        const auto& params = lcioColl->getParameters();
        const auto& fromType = params.getStringVal("FromType");
        if (fromType.length() == 0) {
          // std::cout<<"WARNING: LCRelations "<< name <<" has no 'to' or 'from' set!"<< std::endl;
          continue;
        }
      }
      const auto coll = edmEvent.get(name);
      if (!coll) {
        std::println(std::cerr, "Collection {} not present in edm4hep file", name);
        return 1;
      }

      if (edmEvent.get(name)->size() != (unsigned)lcioColl->getNumberOfElements()) {
        std::println(std::cerr, "Collection {} has different sizes. LCIO: {}, EDM4hep: {}", name,
                     lcioColl->getNumberOfElements(), coll->size());
        return 1;
      }
    }

    const auto objectMapping = ObjectMappings::fromEvent(lcEvent, edmEvent);

    for (const auto& name : *(lcEvent->getCollectionNames())) {
      const auto lcioColl = lcEvent->getCollection(name);
      const auto type = [&edmEvent, &name]() {
        const auto coll = edmEvent.get(name);
        if (coll) {
          return coll->getTypeName();
        }
        static const decltype(coll->getTypeName()) empty = "";
        return empty;
      }();

      ASSERT_COMPARE_OR_EXIT(edm4hep::MCParticleCollection)
      ASSERT_COMPARE_OR_EXIT(edm4hep::ReconstructedParticleCollection)
      ASSERT_COMPARE_OR_EXIT(edm4hep::TrackCollection)
      ASSERT_COMPARE_OR_EXIT(edm4hep::TrackerHit3DCollection)
      ASSERT_COMPARE_OR_EXIT(edm4hep::TrackerHitPlaneCollection)
      ASSERT_COMPARE_OR_EXIT(edm4hep::SimTrackerHitCollection)
      ASSERT_COMPARE_OR_EXIT(edm4hep::CalorimeterHitCollection)
      ASSERT_COMPARE_OR_EXIT(edm4hep::RawCalorimeterHitCollection)
      ASSERT_COMPARE_OR_EXIT(edm4hep::SimCalorimeterHitCollection)
      ASSERT_COMPARE_OR_EXIT(edm4hep::RawTimeSeriesCollection)
      ASSERT_COMPARE_OR_EXIT(edm4hep::ClusterCollection)
      ASSERT_COMPARE_OR_EXIT(edm4hep::VertexCollection)
    }
  }

  return 0;
}
