#include "hSet.h"

#include <format>
#include <iomanip>

#include "hSetBuilder.h"

#include <stdexcept>
#include <ostream>

std::ostream& operator<<(std::ostream& out, const CoordBoxSet& set) {
    out << "{\n" << "  center: " << set.getCenter() << '\n' << "  homeomorphism matrix:\n" << set.
            getHomeomorphismMatrix() << '\n';
    if (!set.isHyperbolic()) {
        out << "  support box: " << set.getSupportBox() << '\n' << "  left unstable boundary: " <<
                set.getLeftUnstableBoundary() << '\n' << "  right unstable boundary: " << set.
                getRightUnstableBoundary() << '\n';
    }
    return out << '}';
}

CoordBoxSet::CoordBoxSet(const IMatrix& homeomorphismMatrix,
                         const IMatrix& homeomorphismInverseMatrix, const IVector& center,
                         const IVector& supportBox, const IVector& leftUnstableBoundary,
                         const IVector& rightUnstableBoundary, const Interval& scale,
                         const std::function<IVector(IVector)>& poincareSectionEmbedding,
                         const std::function<IVector(IVector)>& poincareSectionEmbeddingInverse)
    : homeomorphismMatrix(homeomorphismMatrix),
      homeomorphismInverseMatrix(homeomorphismInverseMatrix), center(center),
      supportBox(supportBox), unstableBoundary{leftUnstableBoundary, rightUnstableBoundary},
      scale(scale), poincareSectionEmbedding(poincareSectionEmbedding),
      poincareSectionEmbeddingInverse(poincareSectionEmbeddingInverse) { }

CoordBoxSet::CoordBoxSet(const IMatrix& homeomorphismMatrix, const IVector& center,
                         const IVector& supportBox, const IVector& leftUnstableBoundary,
                         const IVector& rightUnstableBoundary, const Interval& scale,
                         const std::function<IVector(IVector)>& poincareSectionEmbedding,
                         const std::function<IVector(IVector)>& poincareSectionEmbeddingInverse)
    : homeomorphismMatrix(homeomorphismMatrix),
      homeomorphismInverseMatrix(matrixAlgorithms::gaussInverseMatrix(homeomorphismMatrix)),
      center(center), supportBox(supportBox),
      unstableBoundary{leftUnstableBoundary, rightUnstableBoundary}, scale(scale),
      poincareSectionEmbedding(poincareSectionEmbedding),
      poincareSectionEmbeddingInverse(poincareSectionEmbeddingInverse) { }

CoordBoxSet::CoordBoxSet(const IMatrix& homeomorphismMatrix, const IVector& center,
                         const Interval& scale,
                         const std::function<IVector(IVector)>& poincareSectionEmbedding,
                         const std::function<IVector(IVector)>& poincareSectionEmbeddingInverse)
    : homeomorphismMatrix(homeomorphismMatrix),
      homeomorphismInverseMatrix(matrixAlgorithms::gaussInverseMatrix(homeomorphismMatrix)),
      center(center), supportBox(COORDINATES_BOX),
      unstableBoundary{LEFT_UNSTABLE_BOUNDARY, RIGHT_UNSTABLE_BOUNDARY}, scale(scale),
      poincareSectionEmbedding(poincareSectionEmbedding),
      poincareSectionEmbeddingInverse(poincareSectionEmbeddingInverse) { }

static std::function<IVector(IVector)> identity = [](const auto& v) {
    return v;
};

CoordBoxSet::CoordBoxSet()
    : homeomorphismMatrix({{1}}), homeomorphismInverseMatrix({{1}}), center({}),
      supportBox(COORDINATES_BOX),
      unstableBoundary{LEFT_UNSTABLE_BOUNDARY, RIGHT_UNSTABLE_BOUNDARY}, scale(0),
      poincareSectionEmbedding(identity), poincareSectionEmbeddingInverse(identity) { }


const IMatrix& CoordBoxSet::getHomeomorphismMatrix() const {
    return homeomorphismMatrix;
}

const IMatrix& CoordBoxSet::getHomeomorphismInverseMatrix() const {
    return homeomorphismInverseMatrix;
}

const IVector& CoordBoxSet::getCenter() const {
    return center;
}

const IVector& CoordBoxSet::getSupportBox() const {
    return supportBox;
}

const IVector& CoordBoxSet::getLeftUnstableBoundary() const {
    return unstableBoundary[0];
}

const IVector& CoordBoxSet::getRightUnstableBoundary() const {
    return unstableBoundary[1];
}

const Interval& CoordBoxSet::getScale() const {
    return scale;
}

const std::function<IVector(IVector)>&
CoordBoxSet::getPoincareSectionEmbedding() const {
    return poincareSectionEmbedding;
}

const std::function<IVector(IVector)>&
CoordBoxSet::getPoincareSectionEmbeddingInverse() const {
    return poincareSectionEmbeddingInverse;
}

IVector CoordBoxSet::translateFromCoordinates(const IVector& point) const {
    return homeomorphismMatrix * scale * point + center;
}

IVector CoordBoxSet::translateToCoordinates(const IVector& point) const {
    return homeomorphismInverseMatrix * (point - center) / scale;
}

IVector CoordBoxSet::embedOnPoincareSection(const IVector& v) const {
    return poincareSectionEmbedding(v);
}

IVector CoordBoxSet::projectFromPoincareSection(const IVector& v) const {
    return poincareSectionEmbeddingInverse(v);
}

bool CoordBoxSet::isHyperbolic() const {
    return supportBox == COORDINATES_BOX && unstableBoundary[0] == LEFT_UNSTABLE_BOUNDARY &&
           unstableBoundary[1] == RIGHT_UNSTABLE_BOUNDARY;
}

CoordBoxSet CoordBoxSet::transform(IPoincareMap& pm, IMatrix& derivativeCoordinatesBound) const {
    C0HORect2Set centerSet(embedOnPoincareSection(center));

    const IVector centerImage = projectFromPoincareSection(pm(centerSet));

    IVector newCenter(centerImage.dimension());
    for (int i = 0; i < centerImage.dimension(); ++i) {
        newCenter[i] = centerImage[i].mid();
    }
    const IVector centerResidual = (homeomorphismInverseMatrix * (centerImage - newCenter)) / scale;
    C1HORect2Set hSet(embedOnPoincareSection(translateFromCoordinates(supportBox)));
    interval returnTime;
    IMatrix flowDerivative(3, 3);
    const IVector PX = pm(hSet, flowDerivative, returnTime);
    const IMatrix fullDP = pm.computeDP(PX, flowDerivative, returnTime);
    const IMatrix derivativeBound(2, 2);
    for (int i = 0; i < 2; ++i) {
        for (int j = 0; j < 2; ++j) {
            derivativeBound[i][j] = fullDP[i][j];
        }
    }
    derivativeCoordinatesBound = homeomorphismInverseMatrix * derivativeBound * homeomorphismMatrix;
    auto left = centerResidual + derivativeCoordinatesBound * unstableBoundary[0];
    auto right = centerResidual + derivativeCoordinatesBound * unstableBoundary[1];
    if (left[0].leftBound() > right[0].rightBound()) {
        std::swap(left, right);
    }
    const auto box = centerResidual + derivativeCoordinatesBound * supportBox;
    auto builder = this->toBuilder();
    builder.center = centerImage;
    builder.leftUnstableBoundary = left;
    builder.rightUnstableBoundary = right;
    builder.supportBox = box;
    return builder.build();
}

CoordBoxSet CoordBoxSet::transform(IPoincareMap& pm) const {
    IMatrix derivativeCoordinatesBound(2, 2);
    return transform(pm, derivativeCoordinatesBound);
}

bool CoordBoxSet::covers(const CoordBoxSet& set) const {
    auto& rightBoundary = getRightUnstableBoundary()[0];
    auto& setRightBoundary = set.getRightUnstableBoundary()[0];

    auto& leftBoundary = getLeftUnstableBoundary()[0];
    auto& setLeftBoundary = set.getLeftUnstableBoundary()[0];

    auto& stableBoundary = supportBox[1];
    auto& setStableBoundary = set.supportBox[1];

    const auto isStrictlyLeftOf = [](const Interval& a, const Interval& b) {
        return a.rightBound() < b.leftBound();
    };

    const auto isStrictlyRightOf = [](const Interval& a, const Interval& b) {
        return a.leftBound() > b.rightBound();
    };

    const bool entryAvoided = stableBoundary.subsetInterior(setStableBoundary);
    const bool stretchedNormally = isStrictlyLeftOf(leftBoundary, setLeftBoundary) &&
                                   isStrictlyRightOf(rightBoundary, setRightBoundary);
    const bool stretchedAndReversed = isStrictlyLeftOf(rightBoundary, setLeftBoundary) &&
                                      isStrictlyRightOf(leftBoundary, setRightBoundary);
    return entryAvoided && (stretchedNormally || stretchedAndReversed);
}

bool CoordBoxSet::checkCoveringRelation(IPoincareMap& pm, const CoordBoxSet& coveredSet) const {
    CoordBoxSet _;
    return checkCoveringRelation(pm, coveredSet, _);
}

bool CoordBoxSet::checkCoveringRelation(IPoincareMap& pm, const CoordBoxSet& coveredSet,
                                        CoordBoxSet& imageInCoveredCoordinates) const {
    if (!isHyperbolic() || !coveredSet.isHyperbolic()) {
        throw std::logic_error("Both sets must be hyperbolic in order to check covering relation");
    }

    const CoordBoxSet image = transform(pm);

    const auto switchCoordinates = [&](const IVector& v) {
        return (coveredSet.getHomeomorphismInverseMatrix() * image.getHomeomorphismMatrix()) * v +
               coveredSet.getHomeomorphismInverseMatrix() * (image.center - coveredSet.center) /
               coveredSet.scale;
    };

    auto imageInCoveredCoordinatesBuilder = coveredSet.toBuilder();

    imageInCoveredCoordinatesBuilder.supportBox = switchCoordinates(image.supportBox);

    imageInCoveredCoordinatesBuilder.leftUnstableBoundary = switchCoordinates(
        image.unstableBoundary[0]);

    imageInCoveredCoordinatesBuilder.rightUnstableBoundary = switchCoordinates(
        image.unstableBoundary[1]);

    if (imageInCoveredCoordinatesBuilder.rightUnstableBoundary[0].rightBound() <
        imageInCoveredCoordinatesBuilder.leftUnstableBoundary[0].leftBound()) {
        std::swap(imageInCoveredCoordinatesBuilder.rightUnstableBoundary,
                  imageInCoveredCoordinatesBuilder.leftUnstableBoundary);
    }

    imageInCoveredCoordinates = imageInCoveredCoordinatesBuilder.build();

    return imageInCoveredCoordinates.covers(coveredSet);
}

CoordinatesBoxSetBuilder CoordBoxSet::toBuilder() const {
    return {
        .homeomorphismMatrix = homeomorphismMatrix, .center = center, .supportBox = supportBox,
        .leftUnstableBoundary = unstableBoundary[0], .rightUnstableBoundary = unstableBoundary[1],
        .scale = scale, .poincareSectionEmbedding = poincareSectionEmbedding,
        .poincareSectionEmbeddingInverse = poincareSectionEmbeddingInverse
    };
}
