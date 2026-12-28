use clifmath::{Vec3, vec3};
use std::fs::File;
use std::io::{self, BufRead, Result, Write};
use std::path::Path;

fn read_lines<P>(filename: P) -> io::Result<io::Lines<io::BufReader<File>>>
where
    P: AsRef<Path>,
{
    let file = File::open(filename)?;
    Ok(io::BufReader::new(file).lines())
}

pub fn obj_y_up_to_facelist_z_up(filename: &str) -> (Vec<Vec3<f64>>, Vec<Vec<usize>>) {
    let mut verts = Vec::new();
    let mut faces = Vec::new();

    match read_lines(filename) {
        Ok(lines) => {
            // Consumes the iterator, returns an (Optional) String
            for line in lines {
                if let Ok(l) = line {
                    let parts: Vec<_> = l.split(" ").collect();
                    match parts[0] {
                        "v" => {
                            let x = parts[1].parse().unwrap();
                            let y = -(parts[3].parse::<f64>().unwrap()); // y up to z up
                            let z = parts[2].parse().unwrap();
                            verts.push(vec3(x, y, z));
                        }
                        "f" => faces.push(Vec::from_iter(
                            parts.iter().skip(1).map(|s| s.parse::<usize>().unwrap() - 1),
                        )),
                        _ => (),
                    }
                }
            }
        }
        _ => {
            println!("file with path {} not found.", filename)
        }
    }

    (verts, faces)
}

pub fn save_facelist_to_obj_y_up(
    save_dir: &str,
    filename: &str,
    vert_data: &[Vec3<f64>],
    face_list: &[Vec<usize>],
) -> Result<()> {
    std::fs::create_dir_all(save_dir)?;
    let path = std::path::Path::new(save_dir).join(&filename).with_extension("obj");
    let mut file = std::fs::File::create(path)?;

    for v in vert_data {
        writeln!(file, "v {:.15} {:.15} {:.15}", v.x(), v.z(), -v.y())?;
    }
    for f in face_list {
        writeln!(
            file,
            "f {}",
            f.iter().map(|pt| (pt + 1).to_string()).collect::<Vec<_>>().join(" ")
        )?;
    }
    Ok(())
}
