#include "hSet.h"
#include "hSetBuilder.h"

#include <stdexcept>

namespace {

const IVector COORDINATES_BOX{
    interval(-1, 1),
    interval(-1, 1)
};

const IVector LEFT_UNSTABLE_BOUNDARY{
    interval(-1),
    interval(-1, 1)
};

const IVector RIGHT_UNSTABLE_BOUNDARY{
    interval(1),
    interval(-1, 1)
};

}

CoordinatesBoxSet::CoordinatesBoxSet(
    const IMatrix& homeomorphismMatrix,
    const IMatrix& homeomorphismInverseMatrix,
    const IVector& center,
    const IVector& supportBox,
    const IVector& leftUnstableBoundary,
    const IVector& rightUnstableBoundary,
    const Interval& scale,
    const std::function<IVector(IVector)>& poincareSectionEmbedding,
    const std::function<IVector(IVector)>& poincareSectionEmbeddingInverse)
    : homeomorphismMatrix(homeomorphismMatrix),
      homeomorphismInverseMatrix(homeomorphismInverseMatrix),
      center(center),
      supportBox(supportBox),
      unstableBoundary{leftUnstableBoundary, rightUnstableBoundary},
      scale(scale),
      poincareSectionEmbedding(poincareSectionEmbedding),
      poincareSectionEmbeddingInverse(poincareSectionEmbeddingInverse)
{
}

CoordinatesBoxSet::CoordinatesBoxSet(
    const IMatrix& homeomorphismMatrix,
    const IVector& centerCoordinates,
    const IVector& supportBox,
    const IVector& leftUnstableBoundary,
    const IVector& rightUnstableBoundary,
    const Interval& scale,
    const std::function<IVector(IVector)>& poincareSectionEmbedding,
    const std::function<IVector(IVector)>& poincareSectionEmbeddingInverse)
    : homeomorphismMatrix(homeomorphismMatrix),
      homeomorphismInverseMatrix(
          matrixAlgorithms::gaussInverseMatrix(homeomorphismMatrix)),
      center(centerCoordinates),
      supportBox(supportBox),
      unstableBoundary{leftUnstableBoundary, rightUnstableBoundary},
      scale(scale),
      poincareSectionEmbedding(poincareSectionEmbedding),
      poincareSectionEmbeddingInverse(poincareSectionEmbeddingInverse)
{
}

CoordinatesBoxSet::CoordinatesBoxSet(
    const IMatrix& homeomorphismMatrix,
    const IVector& center,
    const Interval& scale,
    const std::function<IVector(IVector)>& poincareSectionEmbedding,
    const std::function<IVector(IVector)>& poincareSectionEmbeddingInverse)
    : homeomorphismMatrix(homeomorphismMatrix),
      homeomorphismInverseMatrix(
          matrixAlgorithms::gaussInverseMatrix(homeomorphismMatrix)),
      center(center),
      supportBox(COORDINATES_BOX),
      unstableBoundary{LEFT_UNSTABLE_BOUNDARY, RIGHT_UNSTABLE_BOUNDARY},
      scale(scale),
      poincareSectionEmbedding(poincareSectionEmbedding),
      poincareSectionEmbeddingInverse(poincareSectionEmbeddingInverse)
{
}

const IMatrix& CoordinatesBoxSet::getHomeomorphismMatrix() const
{
    return homeomorphismMatrix;
}

const IMatrix& CoordinatesBoxSet::getHomeomorphismInverseMatrix() const
{
    return homeomorphismInverseMatrix;
}

const IVector& CoordinatesBoxSet::getCenter() const
{
    return center;
}

const IVector& CoordinatesBoxSet::getSupportBox() const
{
    return supportBox;
}

const IVector& CoordinatesBoxSet::getLeftUnstableBoundary() const
{
    return unstableBoundary[0];
}

const IVector& CoordinatesBoxSet::getRightUnstableBoundary() const
{
    return unstableBoundary[1];
}

const Interval& CoordinatesBoxSet::getScale() const
{
    return scale;
}

const std::function<IVector(IVector)>&
CoordinatesBoxSet::getPoincareSectionEmbedding() const
{
    return poincareSectionEmbedding;
}

const std::function<IVector(IVector)>&
CoordinatesBoxSet::getPoincareSectionEmbeddingInverse() const
{
    return poincareSectionEmbeddingInverse;
}

IVector CoordinatesBoxSet::translateFromCoordinates(
    const IVector& point) const
{
    return homeomorphismMatrix * scale * point + center;
}

IVector CoordinatesBoxSet::translateToCoordinates(
    const IVector& point) const
{
    return homeomorphismInverseMatrix * (point - center) / scale;
}

IVector CoordinatesBoxSet::embedOnPoincareSection(
    const IVector& v) const
{
    return poincareSectionEmbedding(v);
}

IVector CoordinatesBoxSet::projectFromPoincareSection(
    const IVector& v) const
{
    return poincareSectionEmbeddingInverse(v);
}

bool CoordinatesBoxSet::isHyperbolic() const
{
    return supportBox == COORDINATES_BOX &&
           unstableBoundary[0] == LEFT_UNSTABLE_BOUNDARY &&
           unstableBoundary[1] == RIGHT_UNSTABLE_BOUNDARY;
}

CoordinatesBoxSet CoordinatesBoxSet::transform(
    IPoincareMap& pm,
    IMatrix& derivativeCoordinatesBound) const
{
    C0HORect2Set centerSet(embedOnPoincareSection(center));

    auto centerImage = projectFromPoincareSection(pm(centerSet));
    auto centerImageCoordinates = translateToCoordinates(centerImage);

    C1HORect2Set hSet(
        embedOnPoincareSection(translateFromCoordinates(supportBox)));

    interval returnTime;
    IMatrix flowDerivative(3, 3);

    const IVector PX = pm(hSet, flowDerivative, returnTime);
    const IMatrix fullDP = pm.computeDP(PX, flowDerivative, returnTime);

    IMatrix derivativeBound(2, 2);

    for (int i = 0; i < 2; ++i) {
        for (int j = 0; j < 2; ++j) {
            derivativeBound[i][j] = fullDP[i][j];
        }
    }

    derivativeCoordinatesBound =
        homeomorphismInverseMatrix *
        derivativeBound *
        homeomorphismMatrix;

    auto left =
        centerImageCoordinates +
        derivativeCoordinatesBound * unstableBoundary[0];

    auto right =
        centerImageCoordinates +
        derivativeCoordinatesBound * unstableBoundary[1];

    auto box =
        centerImageCoordinates +
        derivativeCoordinatesBound * supportBox;

    return {
        homeomorphismMatrix,
        homeomorphismInverseMatrix,
        centerImage,
        box,
        left,
        right,
        scale,
        poincareSectionEmbedding,
        poincareSectionEmbeddingInverse
    };
}

CoordinatesBoxSet CoordinatesBoxSet::transform(IPoincareMap& pm) const
{
    IMatrix derivativeCoordinatesBound(2, 2);
    return transform(pm, derivativeCoordinatesBound);
}

int CoordinatesBoxSet::covers(const CoordinatesBoxSet& set)
{
    auto& rightBoundary = getRightUnstableBoundary()[0];
    auto& setRightBoundary = set.getRightUnstableBoundary()[0];

    auto& leftBoundary = getLeftUnstableBoundary()[0];
    auto& setLeftBoundary = set.getLeftUnstableBoundary()[0];

    auto& stableBoundary = supportBox[1];
    auto& setStableBoundary = set.supportBox[1];

    const auto isStrictlyLeftOf =
        [](const Interval& a, const Interval& b) {
            return a.rightBound() < b.leftBound();
        };

    const auto isStrictlyRightOf =
        [](const Interval& a, const Interval& b) {
            return a.leftBound() > b.rightBound();
        };

    const bool entryAvoided =
        stableBoundary.subsetInterior(setStableBoundary);

    if (!entryAvoided) {
        return 0;
    }

    const bool stretchedNormally =
        isStrictlyLeftOf(leftBoundary, setLeftBoundary) &&
        isStrictlyRightOf(rightBoundary, setRightBoundary);

    if (stretchedNormally) {
        return 1;
    }

    const bool stretchedAndReversed =
        isStrictlyLeftOf(rightBoundary, setLeftBoundary) &&
        isStrictlyRightOf(leftBoundary, setRightBoundary);

    if (stretchedAndReversed) {
        return -1;
    }

    return 0;
}

bool CoordinatesBoxSet::checkCoveringRelation(
    IPoincareMap& pm,
    CoordinatesBoxSet coveredSet)
{
    if (!isHyperbolic() || !coveredSet.isHyperbolic()) {
        throw std::logic_error(
            "Both sets must be hyperbolic in order to check covering relation");
    }

    CoordinatesBoxSet image = transform(pm);

    CoordinatesBoxSet imageInCoveredCoordinates(
        coveredSet.homeomorphismMatrix,
        coveredSet.homeomorphismInverseMatrix,
        coveredSet.center,
        coveredSet.translateToCoordinates(
            image.translateFromCoordinates(image.supportBox)),
        coveredSet.translateToCoordinates(
            image.translateFromCoordinates(image.unstableBoundary[0])),
        coveredSet.translateToCoordinates(
            image.translateFromCoordinates(image.unstableBoundary[1])),
        coveredSet.scale,
        poincareSectionEmbedding,
        poincareSectionEmbeddingInverse);

    return imageInCoveredCoordinates.covers(coveredSet);
}

CoordinatesBoxSetBuilder CoordinatesBoxSet::toBuilder() const {
  return {homeomorphismMatrix,
          homeomorphismInverseMatrix,
          center,
          supportBox,
          unstableBoundary,
          scale,
          poincareSectionEmbedding,
          poincareSectionEmbeddingInverse};
}
