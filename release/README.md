# hmftools release tooling

`hmftools-release` builds a module's JAR and Docker image, and publishes releases.
Google Cloud Build runs it for every release tag.
Developers may run the build part locally to obtain a local Docker image.

## Requirements

- Docker
- [uv](https://docs.astral.sh/uv/)

## Releases

Push a tag `<module>-v<version>`, such as `sage-v5.1-beta.5`. The release version is taken from the tag (the root POM version doesn't matter).

### Published Artifacts

| Release | Example tags | Maven | Internal image | Docker Hub image | GitHub release |
| --- | --- | --- | --- | --- | --- |
| App with a Dockerfile, external version | `sage-v5.1`<br>`sage-v5.1-rc.1`<br>`sage-v5.1-beta.5` | Yes | Yes | Yes | Yes |
| App with a Dockerfile, internal version | `sage-v5.1-alpha.1`<br>`sage-v5.1_test`<br>`sage-v5.1-beta.5_test` | Yes | Yes | No | No |
| App without a Dockerfile, external version | `panel-builder-v1.2`<br>`panel-builder-v1.2-rc.1`<br>`panel-builder-v1.2-beta.1` | Yes | No | No | Yes |
| App without a Dockerfile, internal version | `panel-builder-v1.2-alpha.1`<br>`panel-builder-v1.2_test` | Yes | No | No | No |
| Library, any version | `orange-datamodel-v3.0.0`<br>`orange-datamodel-v3.0.0-alpha.1` | Yes | No | No | No |

- External versions are final, `-rc.N` or `-beta.N`, and match `^[0-9.]+(-(beta|rc)\.[0-9]+)*$`. A version with an `-alpha.N` or `_suffix` part is internal.
- Maven, the images and the GitHub release all get the same JAR file.
- The GitHub release attaches the JAR with dependencies.

### Maven

The repository is `https://europe-west4-maven.pkg.dev/hmf-build/hmf-maven`, in the internal Artifact Registry. Every artifact has the group `com.hartwig`.

| Artifact | Version | Files |
| --- | --- | --- |
| The module | `<version>` | POM, JAR, and the JAR with dependencies for an app |
| The parent POM, `hmftools` | `<module>-<version>` | POM |
| Each in-repo dependency, such as `hmf-common` | `<module>-<version>` | POM, JAR, and any test JAR |

The dependencies carry the released module in their version, so that each release has its own copy, built from the same source. For example, `viridian-v1.0-alpha.1` published these artifacts:

- `com.hartwig:viridian:1.0-alpha.1`
- `com.hartwig:hmftools:viridian-1.0-alpha.1`
- `com.hartwig:hmf-common:viridian-1.0-alpha.1`

The files use the standard Maven layout, such as `<repository>/com/hartwig/sage/5.1/sage-5.1-jar-with-dependencies.jar`.

### Images

| Registry | Image | Versions |
| --- | --- | --- |
| Internal Artifact Registry | `europe-west4-docker.pkg.dev/hmf-build/hmf-docker/<module>:<version>` | All |
| Docker Hub | `hartwigmedicalfoundation/<module>:<version>` | External only |

- The platform is `linux/amd64`.
- The JAR is at `/usr/share/java/<module>_v<version>.jar`.
- The run script is `/usr/local/bin/<module>`. Some tools name the module slightly differently in the path.

### CI process

A tag push starts a Cloud Build trigger, which runs the root `cloudbuild.yaml`.

1. Cloud Build fetches the GitHub App key and the Docker Hub password from Secret Manager.
2. `hmftools-release release <tag>` runs with the destinations in `publish_targets.toml`.
   1. It builds and tests the module and its in-repo dependencies in `build.Dockerfile`, which pins the JDK and Maven versions. The build sets the versions from the tag in a copy of the source. Maven deploys to a local staging repository.
   2. It builds the image from that JAR.
   3. It uploads the staged Maven artifacts.
   4. It pushes the images, then creates the GitHub release.

Maven publishing is done first because the repository rejects a version that already exists, so an accidental rerun stops before it pushes any image.

## Local build

You may run the build locally to produce a Docker image for local use, without publishing anything to external repositories.

```shell
uv run --project release hmftools-release build <module>
```

- The version comes from the root POM, such as `sage` at `5.1-SNAPSHOT`. To build the current source at a release version, give a tag such as `sage-v5.1` instead of the module.
- The image is loaded into local Docker as `hartwigmedicalfoundation/<module>:<version>`.
- Images are `linux/amd64`, no matter the architecture of the local machine.
